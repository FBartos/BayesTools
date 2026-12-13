skip_if_not_test_profile(c("visual", "visual-fixture"))

# ============================================================================ #
# TEST FILE: Model Averaging Plots
# ============================================================================ #
#
# PURPOSE:
#   Tests for plot_prior_list, plot_posterior, plot_ensemble_models, and related
#   visualization functions in model averaging.
#   Semantic plot-data companions live in
#   test-model-averaging-plots-edge-cases.R; this file is for presentation
#   regressions that still need rendered visual coverage.
#
# DEPENDENCIES:
#   - vdiffr: Visual regression testing
#   - rjags: For tests using pre-fitted models
#   - common-functions.R: temp_fits_dir, skip_if_no_fits
#
# SKIP CONDITIONS:
#   - skip_if_not_installed("vdiffr"): For visual tests
#   - skip_if_not_visual_fixture_tests(): For visual tests using pre-fitted models
#   - skip_if_no_fits(): For tests using pre-fitted models
#   - skip_on_os(): Multivariate sampling differs across OSes, as do the last
#     bits of prior draws and of base-graphics device coordinates
#
# MODELS/FIXTURES:
#   - fit_summary0, fit_summary1, fit_orthonormal_0, fit_orthonormal_1
#
# TAGS: @evaluation, @visual, @plots, @model-averaging
# ============================================================================ #

source(testthat::test_path("common-functions.R"))

skip_if_not_installed("vdiffr")

test_that("ordered level plots preserve declared curves atoms and custom styles", {
  fixed <- ordered_plot_test_fixture(prior("normal", list(0, 1)), c(.2, .3, .5))
  fixtures <- list(
    raw_custom = fixed$samples,
    pretransformed_custom = transform_factor_samples(fixed$samples),
    intrinsic_gamma = ordered_plot_test_fixture(prior("gamma", list(.5, 1)))$samples,
    zero_share = ordered_plot_test_fixture(prior("normal", list(0, 1)), c(0, .3, .7))$samples,
    point_fixed = ordered_plot_test_fixture(prior("point", list(2)), c(.2, .3, .5))$samples,
    point_last = ordered_plot_test_fixture(prior("point", list(2)))$samples,
    upper_endpoint = ordered_plot_test_fixture(prior("point", list(2)),
      prior("dirichlet", list(c(2, 2, .5))))$samples)
  for(name in names(fixtures)){
    for(backend in c("base", "ggplot")){
      args <- list(samples = fixtures[[name]], parameter = "mu_f", prior = TRUE,
        plot_type = backend, n_points = 64L, n_samples = 128L)
      if(grepl("custom$", name)){
        args$col <- c("red", "blue", "green")
        args$legend_labels <- c("Middle", "Late", "Last")
      }
      if(backend == "base"){
        vdiffr::expect_doppelganger(paste0("ordered-", name, "-base"),
          function() do.call(plot_posterior, args))
      }else{
        vdiffr::expect_doppelganger(paste0("ordered-", name, "-ggplot"),
          do.call(plot_posterior, args))
      }
    }
  }
})

test_that("ordered singular-allocation plots preserve declared curves", {

  # the prior curve's points at its zero boundary follow the last bits of the
  # prior draws, which differ across OSes (Apple silicon)
  skip_on_os(c("mac", "linux", "solaris"))
  samples <- ordered_plot_test_fixture(prior("normal", list(0, 1)))$samples
  args <- list(samples = samples, parameter = "mu_f", prior = TRUE,
    n_points = 64L, n_samples = 128L)
  vdiffr::expect_doppelganger("ordered-singular_allocation-base",
    function() do.call(plot_posterior, c(args, plot_type = "base")))
  vdiffr::expect_doppelganger("ordered-singular_allocation-ggplot",
    do.call(plot_posterior, c(args, plot_type = "ggplot")))
})

test_that("ordered direct mixed-total displays retain declared spike atoms", {
  fixture <- ordered_plot_test_fixture(
    prior_spike_and_slab(prior("point", list(2)), prior("point", list(.5))),
    prior("dirichlet", list(c(2, 2, .5))))
  for(backend in c("base", "ggplot")){
    draw <- function(){
      set.seed(600)
      plot(fixture$prior, show_figures = 3L, plot_type = backend,
        n_points = 64L, n_samples = 128L, xlab = "Level effect")
    }
    vdiffr::expect_doppelganger(paste0("ordered-direct-mixed-spike-", backend),
      if(backend == "base") draw else draw())
  }
})

test_that("ordered direct selections retain original positions", {
  render_selection <- function(prior, show_figures){
    plots <- plot(prior, show_figures = show_figures, plot_type = "ggplot",
      n_points = 64, n_samples = 128, xlab = "Level effect")
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(1L, length(plots))))
    for(i in seq_along(plots)){
      viewport <- grid::viewport(layout.pos.row = 1L, layout.pos.col = i)
      if(is.null(plots[[i]])){
        grid::pushViewport(viewport)
        grid::grid.text(paste("Figure", i, "omitted"))
        grid::popViewport()
      }else{
        print(plots[[i]], newpage = FALSE, vp = viewport)
      }
    }
    grid::popViewport()
  }
  upper <- ordered_plot_test_fixture(prior("point", list(2)),
    prior("dirichlet", list(c(2, 2, .5))))
  vdiffr::expect_doppelganger("ordered-direct-omitted-last-ggplot", function(){
    set.seed(600)
    render_selection(upper$prior, -4L)
  })
  one_visible <- ordered_plot_test_fixture(prior("point", list(2)),
    prior("dirichlet", list(c(.5, .25, .25))))
  vdiffr::expect_doppelganger("ordered-one-visible-multiple-ggplot", function(){
    set.seed(600)
    render_selection(one_visible$prior, -1L)
  })
})

test_that("ordered direct finite point-slab levels show analytic curves and full-total atoms", {
  fixture <- ordered_plot_test_fixture(
    prior_spike_and_slab(prior("point", list(2)), prior("point", list(.5))),
    prior("dirichlet", list(c(2, 2, 2))))
  for(level in c(2L, 4L)){
    for(backend in c("base", "ggplot")){
      draw <- function(){
        set.seed(600)
        plot(fixture$prior, show_figures = level, plot_type = backend, xlim = c(0, 2),
          n_points = 64L, n_samples = 128L, xlab = "Level effect")
      }
      vdiffr::expect_doppelganger(paste0("ordered-finite-pointslab-level", level, "-", backend),
        if(backend == "base") draw else draw())
    }
  }
})

test_that("ordered direct default omits only the reference level", {
  fixture <- ordered_plot_test_fixture(prior("normal", list(0, .5)),
    levels = c("systematic", "alternate", "random"))
  vdiffr::expect_doppelganger("ordered-direct-reference-only-base", function(){
    set.seed(600)
    graphics::par(mfrow = c(1, 2))
    plot(fixture$prior, xlim = c(-3, 3), n_points = 64L, n_samples = 128L, xlab = "Level effect")
  })
  vdiffr::expect_doppelganger("ordered-direct-reference-only-ggplot", function(){
    set.seed(600)
    plots <- plot(fixture$prior, plot_type = "ggplot", xlim = c(-3, 3),
      n_points = 64L, n_samples = 128L, xlab = "Level effect")
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(1L, length(plots))))
    for(i in seq_along(plots)){
      viewport <- grid::viewport(layout.pos.row = 1L, layout.pos.col = i)
      if(is.null(plots[[i]])){
        grid::pushViewport(viewport)
        grid::grid.text(paste("Figure", i, "omitted"))
        grid::popViewport()
      }else print(plots[[i]], newpage = FALSE, vp = viewport)
    }
    grid::popViewport()
  })
})

ordered_model_plot_inputs <- function(){
  models <- lapply(c(.5, 1), function(sd){
    fixture <- ordered_plot_test_fixture(prior("normal", list(0, sd)))
    list(fit = fixture$fit, marglik = bridgesampling_object(0), prior_weights = 1,
      fit_summary = JAGS_estimates_table(fixture$fit, remove_diagnostics = TRUE))
  })
  models <- models_inference(models)
  list(
    models    = models,
    inference = ensemble_inference(models, "mu_f", list(c(FALSE, FALSE))),
    mixed     = mix_posteriors(models, "mu_f", is_null_list = list(c(FALSE, FALSE)), n_samples = 200L, seed = 178)
  )
}

test_that("ordered model estimates have prior and posterior visual coverage", {
  inputs <- ordered_model_plot_inputs()
  for(prior in c(FALSE, TRUE)){
    plots <- plot_ensemble_models(inputs$models, inputs$mixed, inputs$inference, "mu_f", prior = prior, plot_type = "ggplot")
    for(level in c(1L, 3L)){
      vdiffr::expect_doppelganger(paste0("ordered-models-prior-", prior, "-level", level, "-ggplot"), plots[[level]])
    }
  }
})

test_that("ordered model estimates have base-graphics visual coverage", {
  # the dotted zero line ends at the top of the device, at 0 plus the rounding
  # of base graphics, which differs across OSes (Apple silicon)
  skip_on_os(c("mac", "linux", "solaris"))
  inputs <- ordered_model_plot_inputs()
  for(prior in c(FALSE, TRUE)){
    vdiffr::expect_doppelganger(paste0("ordered-models-prior-", prior, "-base"), function(){
      graphics::par(mfrow = c(3, 1))
      plot_ensemble_models(inputs$models, inputs$mixed, inputs$inference, "mu_f", prior = prior)
    })
  }
})

test_that("ordered small-alpha Normal partial priors retain their finite curves", {
  fixture <- ordered_plot_test_fixture(prior("normal", list(0, 1)),
    prior("dirichlet", list(c(.5, .25, .25))))
  for(level in c(2L, 3L)){
    for(backend in c("base", "ggplot")){
      draw <- function(){
        plot(fixture$prior, show_figures = level, plot_type = backend,
          xlim = c(-3, 3), n_points = 64L, xlab = "Level effect")
      }
      vdiffr::expect_doppelganger(paste0("ordered-direct-small-alpha-level", level, "-", backend),
        if(backend == "base") draw else draw())
    }
  }
})

test_that("ordered transformed mixed overlays retain the active probability mapping", {
  fixture <- ordered_plot_test_fixture(prior_spike_and_slab(
    prior("point", list(-2)), prior("point", list(.5))),
    prior("dirichlet", list(c(2, 2, .5))))
  priors <- list(prior("normal", list(0, .5), prior_weights = .5),
    prior("point", list(0), prior_weights = .5))
  for(backend in c("base", "ggplot")){
    draw <- function(){
      base <- plot_prior_list(priors, plot_type = backend, ylim = c(0, 2),
        ylim2 = c(0, .6), xlim = c(-1, 2), xlab = "Transformed effect")
      if(backend == "base"){
        lines(fixture$prior, show_parameter = 3L, n_points = 64L,
          transformation = "exp", col = "orange", lty = 2)
      }else{
        base + geom_prior(fixture$prior, show_parameter = 3L, n_points = 64L,
          transformation = "exp", col = "orange", lty = 2)
      }
    }
    vdiffr::expect_doppelganger(paste0("ordered-transformed-overlay-", backend),
      if(backend == "base") draw else draw())
  }
})


# ============================================================================ #
# SECTION 1: plot_prior_list basic tests
# ============================================================================ #
test_that("plot_prior_list handles simple cases", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Test with a single normal prior
  prior_list_normal <- list(
    p1 = prior("normal", list(0, 1))
  )

  vdiffr::expect_doppelganger("plot-prior-list-single-normal", function() {
    plot_prior_list(prior_list_normal)
  })

  # Test with multiple priors
  prior_list_multi <- list(
    p1 = prior("normal", list(0, 1)),
    p2 = prior("normal", list(1, 0.5)),
    p3 = prior("cauchy", list(0, 1))
  )

  vdiffr::expect_doppelganger("plot-prior-list-multi", function() {
    plot_prior_list(prior_list_multi)
  })

  # Test with gamma prior
  prior_list_gamma <- list(
    p1 = prior("gamma", list(2, 1))
  )

  vdiffr::expect_doppelganger("plot-prior-list-gamma", function() {
    plot_prior_list(prior_list_gamma)
  })

})


test_that("plot_prior_list handles orthonormal priors", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create orthonormal factor prior
  prior_orth <- prior_factor("mnorm", list(mean = 0, sd = 1), contrast = "orthonormal")
  attr(prior_orth, "levels") <- 3

  prior_list <- list(p1 = prior_orth)

  # Base plot
  vdiffr::expect_doppelganger("plot-prior-list-orthonormal-base", function() {
    plot_prior_list(prior_list)
  })

  # ggplot
  vdiffr::expect_doppelganger("plot-prior-list-orthonormal-ggplot", {
    plot_prior_list(prior_list, plot_type = "ggplot")
  })

  vdiffr::expect_doppelganger("plot-prior-list-orthonormal2-ggplot", {
    plot_prior_list(prior_list, plot_type = "ggplot", col = "red", lty = 2, linetype = 2)
  })

  # Create orthonormal factor prior with spike
  prior_orth0 <- prior_factor("spike", list(0), contrast = "orthonormal")
  attr(prior_orth0, "levels") <- 3

  prior_list0 <- list(p1 = prior_orth0)

  # Base plot
  vdiffr::expect_doppelganger("plot-prior-list-orthonormal-spike", function() {
    plot_prior_list(prior_list0)
  })

  prior_list2 <- list(
    p1 = prior_orth,
    p2 = prior_orth0
  )

  # Base plot with transformation
  vdiffr::expect_doppelganger("prior-list-orthonormal-spike-and-slab", function() {
    suppressMessages(plot_prior_list(prior_list2, transformation = "exp", transformation_settings = TRUE, xlim = c(0.01, 5)))
  })

})


test_that("plot_prior_list handles meandif priors", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create meandif factor prior
  prior_md <- prior_factor("mnorm", list(mean = 0, sd = 0.5), contrast = "meandif")
  attr(prior_md, "levels") <- 3

  prior_list <- list(p1 = prior_md)

  # Base plot
  vdiffr::expect_doppelganger("plot-prior-list-meandif-base", function() {
    plot_prior_list(prior_list)
  })

  # ggplot
  vdiffr::expect_doppelganger("plot-prior-list-meandif-ggplot", {
    plot_prior_list(prior_list, plot_type = "ggplot")
  })

})


test_that("plot_prior_list handles weightfunction priors", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create one-sided weightfunction prior
  wf_prior <- prior_weightfunction("one-sided", c(0.05), wf_cumulative(c(1, 1)))

  prior_list_wf <- list(p1 = wf_prior)

  vdiffr::expect_doppelganger("plot-prior-list-weightfunction", function() {
    plot_prior_list(prior_list_wf)
  })

  # Test ggplot version
  vdiffr::expect_doppelganger("plot-prior-list-weightfunction-ggplot", {
    plot_prior_list(prior_list_wf, plot_type = "ggplot")
  })

})


test_that("scale_y2 is handled correctly for mixed distributions", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create a list with both continuous and point priors
  prior_list <- list(
    p1 = prior("normal", list(0, 1)),
    p2 = prior("spike", list(0))
  )

  # Base plot should handle dual y-axis
  vdiffr::expect_doppelganger("plot-prior-list-dual-axis", function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mar = oldpar[["mar"]]))
    par(mar = c(4, 4, 1, 4))
    plot_prior_list(prior_list)
  })

  # ggplot should handle it differently
  vdiffr::expect_doppelganger("plot-prior-list-dual-axis-ggplot", {
    plot_prior_list(prior_list, plot_type = "ggplot")
  })

})


# ============================================================================ #
# SECTION 2: lines_prior_list tests
# ============================================================================ #
test_that("lines_prior_list handles various configurations", {
  skip_if_not_visual_tests()
  set.seed(1)
  prior_list <- list(
    p1 = prior("normal", list(0, 1)),
    p2 = prior("normal", list(0, 2))
  )

  # Test adding lines to existing plot
  vdiffr::expect_doppelganger("lines-prior-list-add", function() {
    plot(NULL, xlim = c(-5, 5), ylim = c(0, 0.5), xlab = "", ylab = "")
    lines_prior_list(prior_list, col = "red", lwd = 2)
  })

  # Test with custom xlim
  vdiffr::expect_doppelganger("lines-prior-list-xlim", function() {
    plot(NULL, xlim = c(-3, 3), ylim = c(0, 0.5), xlab = "", ylab = "")
    lines_prior_list(prior_list, xlim = c(-3, 3), col = "blue")
  })

})


# ============================================================================ #
# SECTION 3: geom_prior_list tests
# ============================================================================ #
test_that("geom_prior_list handles various configurations", {
  skip_if_not_visual_tests()
  set.seed(1)
  prior_list <- list(
    p1 = prior("normal", list(0, 1)),
    p2 = prior("spike", list(0.5))
  )

  # Test adding to ggplot
  vdiffr::expect_doppelganger("geom-prior-list-add", {
    ggplot2::ggplot() +
      ggplot2::xlim(-4, 4) +
      ggplot2::ylim(0, 1) +
      geom_prior_list(prior_list, col = "red")
  })

})


# ============================================================================ #
# SECTION 4: plot_posterior tests
# ============================================================================ #
test_that("plot_posterior handles various sample types", {
  set.seed(1)
  skip_if_not_visual_fixture_tests()
  skip_if_not_installed("rjags")
  skip_on_cran()
  skip_if_no_fits()

  # Load fits
  fit_summary0 <- readRDS(file.path(temp_fits_dir, "fit_summary0.RDS"))
  marglik_summary0 <- readRDS(file.path(temp_marglik_dir, "fit_summary0.RDS"))

  fit_summary1 <- readRDS(file.path(temp_fits_dir, "fit_summary1.RDS"))
  marglik_summary1 <- readRDS(file.path(temp_marglik_dir, "fit_summary1.RDS"))

  models <- list(
    list(fit = fit_summary0, marglik = marglik_summary0, prior_weights = 1),
    list(fit = fit_summary1, marglik = marglik_summary1, prior_weights = 1)
  )

  mixed_posteriors <- mix_posteriors(
    model_list = models,
    parameters = c("m", "omega"),
    is_null_list = list("m" = c(FALSE, FALSE), "omega" = c(TRUE, FALSE)),
    seed = 1,
    n_samples = 1000
  )

  # Test simple posterior plot
  vdiffr::expect_doppelganger("plot-posterior-simple", function() {
    plot_posterior(mixed_posteriors, "m")
  })

  # Test with prior overlay
  vdiffr::expect_doppelganger("plot-posterior-with-prior", function() {
    plot_posterior(mixed_posteriors, "m", prior = TRUE)
  })

  # Test ggplot version
  vdiffr::expect_doppelganger("plot-posterior-ggplot", {
    plot_posterior(mixed_posteriors, "m", plot_type = "ggplot")
  })

  # Test with custom xlim
  vdiffr::expect_doppelganger("plot-posterior-xlim", function() {
    plot_posterior(mixed_posteriors, "m", xlim = c(-2, 2))
  })

})


test_that("plot_posterior handles weightfunction posteriors", {
  set.seed(1)
  skip_if_not_visual_fixture_tests()
  skip_if_not_installed("rjags")
  skip_on_cran()
  skip_if_no_fits()

  # Load fits
  fit_summary0 <- readRDS(file.path(temp_fits_dir, "fit_summary0.RDS"))
  marglik_summary0 <- readRDS(file.path(temp_marglik_dir, "fit_summary0.RDS"))

  fit_summary1 <- readRDS(file.path(temp_fits_dir, "fit_summary1.RDS"))
  marglik_summary1 <- readRDS(file.path(temp_marglik_dir, "fit_summary1.RDS"))

  models <- list(
    list(fit = fit_summary0, marglik = marglik_summary0, prior_weights = 1),
    list(fit = fit_summary1, marglik = marglik_summary1, prior_weights = 1)
  )

  mixed_posteriors <- mix_posteriors(
    model_list = models,
    parameters = c("m", "omega"),
    is_null_list = list("m" = c(FALSE, FALSE), "omega" = c(TRUE, FALSE)),
    seed = 1,
    n_samples = 1000
  )

  # Test weightfunction posterior plot
  vdiffr::expect_doppelganger("plot-posterior-omega", function() {
    plot_posterior(mixed_posteriors, "omega", n_points = 50, n_samples = 500)
  })

})


# ============================================================================ #
# SECTION 5: plot_ensemble_models tests
# ============================================================================ #
test_that("plot_ensemble_models handles various configurations", {
  set.seed(1)
  skip_if_not_visual_fixture_tests()
  skip_if_not_installed("rjags")
  skip_on_cran()
  skip_if_no_fits()

  # Load fits
  fit_summary0 <- readRDS(file.path(temp_fits_dir, "fit_summary0.RDS"))
  marglik_summary0 <- readRDS(file.path(temp_marglik_dir, "fit_summary0.RDS"))

  fit_summary1 <- readRDS(file.path(temp_fits_dir, "fit_summary1.RDS"))
  marglik_summary1 <- readRDS(file.path(temp_marglik_dir, "fit_summary1.RDS"))

  models <- list(
    list(fit = fit_summary0, marglik = marglik_summary0, prior_weights = 1, fit_summary = runjags_estimates_table(fit_summary0)),
    list(fit = fit_summary1, marglik = marglik_summary1, prior_weights = 1, fit_summary = runjags_estimates_table(fit_summary1))
  )
  models <- models_inference(models)

  inference <- ensemble_inference(
    model_list = models,
    parameters = c("m"),
    is_null_list = list("m" = c(FALSE, FALSE))
  )

  mixed_posteriors <- mix_posteriors(
    model_list = models,
    parameters = c("m"),
    is_null_list = list("m" = c(FALSE, FALSE)),
    seed = 1,
    n_samples = 1000
  )

  # Test basic plot_ensemble_models
  vdiffr::expect_doppelganger("plot-models-basic", function() {
    plot_ensemble_models(models, mixed_posteriors, inference, "m")
  })

  # Test ggplot version
  vdiffr::expect_doppelganger("plot-models-ggplot", {
    plot_ensemble_models(models, mixed_posteriors, inference, "m", plot_type = "ggplot")
  })

})


test_that("plot_ensemble_models handles order argument", {
  set.seed(1)
  skip_if_not_visual_fixture_tests()
  skip_if_not_installed("rjags")
  skip_on_cran()
  skip_if_no_fits()

  # Load fits
  fit_summary0 <- readRDS(file.path(temp_fits_dir, "fit_summary0.RDS"))
  marglik_summary0 <- readRDS(file.path(temp_marglik_dir, "fit_summary0.RDS"))

  fit_summary1 <- readRDS(file.path(temp_fits_dir, "fit_summary1.RDS"))
  marglik_summary1 <- readRDS(file.path(temp_marglik_dir, "fit_summary1.RDS"))

  models <- list(
    list(fit = fit_summary0, marglik = marglik_summary0, prior_weights = 1, fit_summary = runjags_estimates_table(fit_summary0)),
    list(fit = fit_summary1, marglik = marglik_summary1, prior_weights = 1, fit_summary = runjags_estimates_table(fit_summary1))
  )
  models <- models_inference(models)

  inference <- ensemble_inference(
    model_list = models,
    parameters = c("m"),
    is_null_list = list("m" = c(FALSE, FALSE))
  )

  mixed_posteriors <- mix_posteriors(
    model_list = models,
    parameters = c("m"),
    is_null_list = list("m" = c(FALSE, FALSE)),
    seed = 1,
    n_samples = 1000
  )

  # Test with order = decreasing by estimate
  vdiffr::expect_doppelganger("plot-models-order-decreasing-estimate", function() {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", order = list("decreasing", "estimate"))
  })

  # Test with order = increasing by BF
  vdiffr::expect_doppelganger("plot-models-order-increasing-bf", function() {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", order = list("decreasing", "BF"))
  })

  # Test with order = decreasing by probability
  vdiffr::expect_doppelganger("plot-models-order-decreasing-prob", function() {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", order = list("decreasing", "probability"))
  })

  # Test with transformation
  vdiffr::expect_doppelganger("plot-models-order-trans", function() {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", transformation = "exp")
  })

  # Test with transformation and prior
  vdiffr::expect_doppelganger("plot-models-order-trans-prior", function() {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", prior = TRUE, transformation = "exp")
  })

  # Test with transformation ggplot
  vdiffr::expect_doppelganger("plot-models-order-trans-ggplot", {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", transformation = "exp", plot_type = "ggplot")
  })

  # Test with transformation and prior ggplot
  vdiffr::expect_doppelganger("plot-models-order-trans-prior-ggplot", {
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, "m", prior = TRUE, transformation = "exp", plot_type = "ggplot")
  })

})


test_that("plot_ensemble_models handles orthonormal priors", {
  set.seed(1)
  skip_if_not_visual_fixture_tests()
  skip_if_not_installed("rjags")
  skip_on_cran()
  skip_if_no_fits()
  skip_on_os(c("mac", "linux", "solaris"))

  # Load orthonormal models with marginal likelihoods
  fit_orthonormal_0 <- readRDS(file.path(temp_fits_dir, "fit_orthonormal_0.RDS"))
  marglik_orthonormal_0 <- readRDS(file.path(temp_marglik_dir, "fit_orthonormal_0.RDS"))

  fit_orthonormal_1 <- readRDS(file.path(temp_fits_dir, "fit_orthonormal_1.RDS"))
  marglik_orthonormal_1 <- readRDS(file.path(temp_marglik_dir, "fit_orthonormal_1.RDS"))

  models <- list(
    list(fit = fit_orthonormal_0, marglik = marglik_orthonormal_0, prior_weights = 1,
         fit_summary = suppressMessages(runjags_estimates_table(fit_orthonormal_0, transform_factors = TRUE))),
    list(fit = fit_orthonormal_1, marglik = marglik_orthonormal_1, prior_weights = 1,
         fit_summary = suppressMessages(runjags_estimates_table(fit_orthonormal_1, transform_factors = TRUE)))
  )
  models <- models_inference(models)

  # Get factor parameter names from the model
  prior_list <- attr(fit_orthonormal_1, "prior_list")
  factor_params <- names(prior_list)[sapply(prior_list, is.prior.factor)]

  inference <- ensemble_inference(
    model_list = models,
    parameters = factor_params,
    is_null_list = setNames(list(c(TRUE, FALSE)), factor_params)
  )

  mixed_posteriors <- mix_posteriors(
    model_list = models,
    parameters = factor_params,
    is_null_list = setNames(list(c(TRUE, FALSE)), factor_params),
    seed = 1,
    n_samples = 1000
  )

  # Test with orthonormal priors
  vdiffr::expect_doppelganger("plot-models-orthonormal", function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mar = oldpar[["mar"]]))
    par(mar = c(4, 4, 1, 4), mfrow = c(3, 1))
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, factor_params)
  })

  vdiffr::expect_doppelganger("plot-models-orthonormal-2", function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mar = oldpar[["mar"]]))
    par(mar = c(4, 4, 1, 4), mfrow = c(3, 1))
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, factor_params, transformation = "exp")
  })

  vdiffr::expect_doppelganger("plot-models-orthonormal-3", function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mar = oldpar[["mar"]]))
    par(mar = c(4, 4, 1, 4), mfrow = c(3, 1))
    BayesTools::plot_ensemble_models(models, mixed_posteriors, inference, factor_params, transformation = "exp", prior = TRUE)
  })

})


# ============================================================================ #
# SECTION 6: .plot_prior_list.factor tests
# ============================================================================ #
test_that(".plot_prior_list.factor handles point priors within factor", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Test factor prior with spike
  prior_spike <- prior("spike", list(0))
  prior_factor_treat <- prior_factor("normal", list(mean = 0, sd = 1), contrast = "treatment")
  attr(prior_factor_treat, "levels") <- 3

  prior_list <- list(p1 = prior_spike, p2 = prior_factor_treat)

  vdiffr::expect_doppelganger("plot-factor-with-spike", function() {
    plot_prior_list(prior_list)
  })

  vdiffr::expect_doppelganger("plot-factor-with-spike-trans", function() {
    plot_prior_list(prior_list, transformation = "tanh")
  })

  vdiffr::expect_doppelganger("plot-factor-with-spike-trans-settings", function() {
    plot_prior_list(prior_list, transformation = "tanh", transformation_settings = T, xlim = c(-0.5, 0.5))
  })

})


test_that(".plot_prior_list.factor handles transformation", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create treatment factor prior with normal distribution
  prior_treat <- prior_factor("normal", list(mean = 0, sd = 0.5), contrast = "treatment")
  attr(prior_treat, "levels") <- 3

  prior_list <- list(p1 = prior_treat)

  vdiffr::expect_doppelganger("plot-factor-transformation", function() {
    plot_prior_list(prior_list, transformation = "exp")
  })

})

# ============================================================================ #
# SECTION: get_scale_transformation with plotting
# ============================================================================ #

test_that("exp_lin transformation functions are defined correctly", {
  skip_if_not_visual_tests()
  # Test that exp_lin transformation is correctly defined
  # (used for log-intercept unscaling)

  # Get the transformation functions
  trans_funcs <- BayesTools:::.density.prior_transformation_functions("exp_lin")

  # Verify the functions exist
  expect_true(is.function(trans_funcs$fun))
  expect_true(is.function(trans_funcs$inv))
  expect_true(is.function(trans_funcs$jac))

  # Test the transformation: exp(a + b * log(x))
  x <- 2
  a <- 0.5
  b <- 1.3

  # fun: compare against the closed form
  expected <- exp(a + b * log(x))
  expect_equal(trans_funcs$fun(x, a, b), expected)

  # inv: should reverse the transformation
  y <- trans_funcs$fun(x, a, b)
  expect_equal(trans_funcs$inv(y, a, b), x, tolerance = 1e-10)

  # jac: derivative of the transformation at the original value
  expect_equal(trans_funcs$jac(x, a, b), b * y / x)
  expect_equal(trans_funcs$jac(x, 0, 1), 1)
})

test_that("linear transformation matches expected behavior", {
  skip_if_not_visual_tests()
  set.seed(1)

  # Create a normal prior
  prior_list <- list(p1 = prior("normal", list(0, 1)))

  # Apply linear transformation: a + b*x with a=0, b=0.5
  # This should compress the distribution by half
  vdiffr::expect_doppelganger("plot-normal-lin-compress", function() {
    plot_prior_list(prior_list,
                    transformation = "lin",
                    transformation_arguments = list(a = 0, b = 0.5))
  })

  # Apply linear transformation with offset: a + b*x with a=2, b=0.5
  # This should compress and shift
  vdiffr::expect_doppelganger("plot-normal-lin-shift-compress", function() {
    plot_prior_list(prior_list,
                    transformation = "lin",
                    transformation_arguments = list(a = 2, b = 0.5))
  })
})


# ============================================================================ #
# SECTION: transform_scaled visual tests
# ============================================================================ #
# These tests use pre-fitted regression models with formula_scale to visually
# verify that the transform_scaled feature correctly transforms priors and
# posteriors from standardized to original scale.

.make_fake_scaled_formula_fit <- function(prior_list, posterior_samples, formula_scale) {
  fit <- test_fit_from_chains(coda::mcmc(posterior_samples))

  attr(fit, "prior_list") <- prior_list
  attr(fit, "formula_scale") <- formula_scale

  attach_test_parameter_map(fit)
}

.integrate_density_mass <- function(x, y) {
  sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
}


test_that("transform_scaled is auto-detected from samples attribute", {
  skip_if_not_visual_fixture_tests()
  skip_if_no_fits()

  # Load a model with formula_scale
  fit_path <- file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS")
  skip_if_not(file.exists(fit_path), "Pre-fitted model not available")

  fit <- readRDS(fit_path)

  # Extract with transform_scaled = TRUE
  samples_scaled <- as_mixed_posteriors(fit, parameters = "mu_intercept", transform_scaled = TRUE)

  # Verify the attribute is set

  expect_true(isTRUE(.bt_meta_get(samples_scaled, "transform_scaled")))
  expect_false(is.null(.bt_meta_get(samples_scaled, "prior_densities")))
  expect_null(attr(samples_scaled, "prior_samples"))

  # Extract without transform_scaled
  samples_unscaled <- as_mixed_posteriors(fit, parameters = "mu_intercept", transform_scaled = FALSE)

  # Verify the attribute is NOT set
  expect_null(.bt_meta_get(samples_unscaled, "transform_scaled"))
})


test_that("linear prior density helper preserves transformed point masses", {
  skip_if_not_visual_tests()
  plot_data <- BayesTools:::.prior_linear_density_to_plot_data(
    BayesTools:::.prior_linear_density_point(0),
    n_points = 128
  )

  expect_true(any(vapply(plot_data, inherits, logical(1), what = "density.prior.point")))
  expect_false(any(vapply(plot_data, inherits, logical(1), what = "density.prior.simple")))
  expect_equal(plot_data[[1]]$x, 0)
  expect_equal(plot_data[[1]]$y, 1)
})

test_that("transform_scaled helper preserves total mass for mixed point-continuous priors", {
  skip_if_not_visual_tests()
  prior_density <- BayesTools:::.prior_linear_combination_density(
    prior_list = list(x = prior_mixture(
      list(
        prior("spike", list(0), prior_weights = 1),
        prior("normal", list(1, 0.25), prior_weights = 4)
      ),
      is_null = c(TRUE, FALSE)
    )),
    weights = c(x = 1),
    n_grid = 512
  )
  plot_data <- BayesTools:::.prior_linear_density_to_plot_data(
    prior_density,
    n_points = 512
  )

  density_data <- plot_data[[which(vapply(plot_data, inherits, logical(1), what = "density.prior.simple"))]]
  point_mass <- sum(vapply(
    plot_data[vapply(plot_data, inherits, logical(1), what = "density.prior.point")],
    function(item) item$y,
    numeric(1)
  ))

  expect_equal(.integrate_density_mass(density_data$x, density_data$y) + point_mass, 1, tolerance = 0.03)
})

test_that("transform_scaled helper preserves total mass under user transformations", {
  skip_if_not_visual_tests()
  prior_density <- BayesTools:::.prior_linear_combination_density(
    prior_list = list(x = prior_mixture(
      list(
        prior("spike", list(0), prior_weights = 3),
        prior("normal", list(1.5, 0.4), prior_weights = 17)
      ),
      is_null = c(TRUE, FALSE)
    )),
    weights = c(x = 1),
    n_grid = 512
  )
  plot_data <- BayesTools:::.prior_linear_density_to_plot_data(
    prior_density,
    n_points = 512,
    transformation = "lin",
    transformation_arguments = list(a = 2, b = 0.5)
  )

  density_data <- plot_data[[which(vapply(plot_data, inherits, logical(1), what = "density.prior.simple"))]]
  point_data <- plot_data[vapply(plot_data, inherits, logical(1), what = "density.prior.point")]
  point_mass <- sum(vapply(point_data, function(item) item$y, numeric(1)))

  expect_equal(point_data[[1]]$x, 2)
  expect_equal(.integrate_density_mass(density_data$x, density_data$y) + point_mass, 1, tolerance = 0.03)
})

test_that("plot_posterior errors when transformed prior densities are missing", {
  skip_if_not_visual_tests()
  sample_entry <- .bt_meta_update(
    structure(rnorm(64), class = c("mixed_posteriors.formula", "mixed_posteriors.simple", "mixed_posteriors"), prior_list = list(prior("normal", list(0, 1)))),
    formula_parameter = "mu"
  )
  samples <- .bt_meta_update(
    structure(list(mu_x1 = sample_entry), class = c("as_mixed_posteriors", "mixed_posteriors")),
    transform_scaled = TRUE
  )

  expect_error(
    plot_posterior(samples, "mu_x1", prior = TRUE, plot_type = "ggplot"),
    "no prior densities found"
  )
})


test_that("transform_scaled visual: spike prior remains atomic", {
  skip_if_not_visual_tests()
  skip_on_cran()

  set.seed(123)

  prior_list <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x1 = prior("spike", list(0))
  )
  for(i in seq_along(prior_list)){
    attr(prior_list[[i]], "parameter") <- "mu"
  }

  formula_scale <- list(mu = formula_scale_for_test(~ x1, list(x1 = list(mean = 5, sd = 2))))
  attr(formula_scale$mu, "log_intercept") <- FALSE

  posterior_samples <- cbind(
    mu_intercept = rnorm(4000, 0, 1),
    mu_x1 = rnorm(4000, 0.25, 0.20)
  )

  fit <- .make_fake_scaled_formula_fit(prior_list, posterior_samples, formula_scale)
  samples_scaled <- as_mixed_posteriors(
    fit,
    parameters = "mu_x1",
    transform_scaled = TRUE,
    n_prior_samples = 20000
  )

  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(.bt_meta_get(samples_scaled, "prior_densities")$mu_x1, 0),
    1
  )

  vdiffr::expect_doppelganger("transform-scaled-spike-only-prior", function() {
    plot_posterior(
      samples_scaled,
      "mu_x1",
      prior = TRUE,
      main = "Spike Prior (Original Scale)",
      dots_prior = list(col = "grey"),
      xlim = c(-1, 1)
    )
  })
})


test_that("transform_scaled visual: conditional mixture prior removes spike", {
  skip_if_not_visual_tests()
  skip_on_cran()

  set.seed(124)

  prior_list <- list(
    mu_intercept = prior("normal", list(0, 1)),
    mu_x1 = prior_mixture(
      list(
        prior("spike", list(0), prior_weights = 1),
        prior("normal", list(0.6, 0.4), prior_weights = 1)
      ),
      is_null = c(TRUE, FALSE)
    )
  )
  for(i in seq_along(prior_list)){
    attr(prior_list[[i]], "parameter") <- "mu"
  }

  formula_scale <- list(mu = formula_scale_for_test(~ x1, list(x1 = list(mean = 5, sd = 2))))
  attr(formula_scale$mu, "log_intercept") <- FALSE

  indicator <- sample(c(1L, 2L), size = 4000, replace = TRUE)
  posterior_samples <- cbind(
    mu_intercept = rnorm(4000, 0, 1),
    mu_x1 = ifelse(indicator == 1L, 0, rnorm(4000, 0.6, 0.4)),
    mu_x1_indicator = indicator
  )

  fit <- .make_fake_scaled_formula_fit(prior_list, posterior_samples, formula_scale)
  samples_unconditional <- as_mixed_posteriors(
    fit,
    parameters = "mu_x1",
    transform_scaled = TRUE,
    n_prior_samples = 20000
  )
  samples_conditional <- as_mixed_posteriors(
    fit,
    parameters = "mu_x1",
    conditional = "mu_x1",
    transform_scaled = TRUE,
    n_prior_samples = 20000
  )

  expect_gt(
    BayesTools:::.prior_linear_density_point_mass(.bt_meta_get(samples_unconditional, "prior_densities")$mu_x1, 0),
    0
  )
  expect_equal(
    BayesTools:::.prior_linear_density_point_mass(.bt_meta_get(samples_conditional, "prior_densities")$mu_x1, 0),
    0
  )

  vdiffr::expect_doppelganger("ts-conditional-mixture-prior", function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mfrow = oldpar[["mfrow"]]))
    par(mfrow = c(1, 2))

    plot_posterior(
      samples_unconditional,
      "mu_x1",
      prior = TRUE,
      main = "Mixture Prior (Unconditional)",
      dots_prior = list(col = "grey"),
      xlim = c(-1, 2)
    )

    plot_posterior(
      samples_conditional,
      "mu_x1",
      prior = TRUE,
      main = "Mixture Prior (Conditional Alt)",
      dots_prior = list(col = "grey"),
      xlim = c(-1, 2)
    )
  })
})


test_that("transform_scaled visual: auto-scaled continuous predictors intercept", {
  skip_if_not_visual_fixture_tests()
  skip_on_cran()
  skip_if_no_fits()

  fit_path <- file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS")
  skip_if_not(file.exists(fit_path), "Pre-fitted model not available")

  fit <- readRDS(fit_path)

  # Extract posteriors with and without transform_scaled
  samples_scaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                        transform_scaled = TRUE)
  samples_unscaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                          transform_scaled = FALSE)

  # Visual test: intercept - scaled (left) vs original (right)
  vdiffr::expect_doppelganger("transform-scaled-intercept-comparison", function() {
    par(mfrow = c(1, 2))

    # Left: Standardized scale
    plot_posterior(samples_unscaled, "mu_intercept", prior = TRUE,
                   main = "Intercept (Standardized Scale)", dots_prior = list(col = "grey"))

    # Right: Original scale (auto-detected from samples)
    plot_posterior(samples_scaled, "mu_intercept", prior = TRUE,
                   main = "Intercept (Original Scale)", dots_prior = list(col = "grey"))
  })
})


test_that("transform_scaled visual: auto-scaled continuous predictor coefficient", {
  skip_if_not_visual_fixture_tests()
  skip_on_cran()
  skip_if_no_fits()

  fit_path <- file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS")
  skip_if_not(file.exists(fit_path), "Pre-fitted model not available")

  fit      <- readRDS(fit_path)

  samples_scaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                        transform_scaled = TRUE, n_prior_samples = 1e5)
  samples_unscaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                          transform_scaled = FALSE)

  # Visual test: coefficient x_cont1 - scaled (left) vs original (right)
  vdiffr::expect_doppelganger("transform-scaled-coef-x_cont1-comparison", function() {
    par(mfrow = c(1, 2))

    # Left: Standardized scale
    plot_posterior(samples_unscaled, "mu_x_cont1", prior = TRUE,
                   main = "x_cont1 (Standardized Scale)", dots_prior = list(col = "grey"))

    # Right: Original scale (auto-detected from samples)
    plot_posterior(samples_scaled, "mu_x_cont1", prior = TRUE,
                   main = "x_cont1 (Original Scale)", dots_prior = list(col = "grey"))
  })

  # Visual test: coefficient x_cont2
  vdiffr::expect_doppelganger("transform-scaled-coef-x_cont2-comparison", function() {
    par(mfrow = c(1, 2))

    plot_posterior(samples_unscaled, "mu_x_cont2", prior = TRUE,
                   main = "x_cont2 (Standardized Scale)", dots_prior = list(col = "grey"))

    plot_posterior(samples_scaled, "mu_x_cont2", prior = TRUE,
                   main = "x_cont2 (Original Scale)", dots_prior = list(col = "grey"))
  })
})


test_that("transform_scaled visual: all parameters side-by-side", {
  skip_if_not_visual_fixture_tests()
  skip_on_cran()
  skip_if_no_fits()

  fit_path <- file.path(temp_fits_dir, "fit_formula_auto_scaled.RDS")
  skip_if_not(file.exists(fit_path), "Pre-fitted model not available")

  fit      <- readRDS(fit_path)

  samples_scaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                        transform_scaled = TRUE)
  samples_unscaled <- as_mixed_posteriors(fit, parameters = c("mu_intercept", "mu_x_cont1", "mu_x_cont2"),
                                          transform_scaled = FALSE)

  # Visual test: 3x2 grid showing all parameters
  vdiffr::expect_doppelganger("transform-scaled-all-params-grid", function() {
    par(mfrow = c(3, 2), mar = c(4, 4, 2, 1))

    # Row 1: Intercept
    plot_posterior(samples_unscaled, "mu_intercept", prior = TRUE, main = "Intercept (Scaled)", dots_prior = list(col = "grey"))
    plot_posterior(samples_scaled, "mu_intercept", prior = TRUE, main = "Intercept (Original)", dots_prior = list(col = "grey"))

    # Row 2: x_cont1
    plot_posterior(samples_unscaled, "mu_x_cont1", prior = TRUE, main = "x_cont1 (Scaled)", dots_prior = list(col = "grey"))
    plot_posterior(samples_scaled, "mu_x_cont1", prior = TRUE, main = "x_cont1 (Original)", dots_prior = list(col = "grey"))

    # Row 3: x_cont2
    plot_posterior(samples_unscaled, "mu_x_cont2", prior = TRUE, main = "x_cont2 (Scaled)", dots_prior = list(col = "grey"))
    plot_posterior(samples_scaled, "mu_x_cont2", prior = TRUE, main = "x_cont2 (Original)", dots_prior = list(col = "grey"))
  })
})


test_that("transform_scaled visual: dual parameter regression with log(intercept)", {
  skip_if_not_visual_fixture_tests()
  skip_on_cran()
  skip_if_no_fits()

  fit_path <- file.path(temp_fits_dir, "fit_dual_param_regression.RDS")
  fit <- readRDS(fit_path)

  # Get available mu parameters (those with formula_scale applied)
  params <- names(attr(fit, "prior_list"))
  sigma_params <- params[grepl("^log_sigma_", params)]

  samples_scaled <- as_mixed_posteriors(fit, parameters = sigma_params, transform_scaled = TRUE)
  samples_unscaled <- as_mixed_posteriors(fit, parameters = sigma_params, transform_scaled = FALSE)

  # Visual test: intercept for dual-parameter model
  vdiffr::expect_doppelganger("transform-scaled-dual-param-intercept", function() {
    par(mfrow = c(2, 2))
    plot_posterior(samples_unscaled, "log_sigma_intercept", prior = TRUE, main = "Dual: Intercept (Scaled)", dots_prior = list(col = "grey"), xlim = c(0, 1))
    plot_posterior(samples_scaled, "log_sigma_intercept", prior = TRUE, main = "Dual: Intercept (Original)", dots_prior = list(col = "grey"), xlim = c(0, 1))
    plot_posterior(samples_unscaled, "log_sigma_x_sigma", prior = TRUE, main = "Dual: Slope (Scaled)", dots_prior = list(col = "grey"), xlim = c(-1, 1))
    plot_posterior(samples_scaled, "log_sigma_x_sigma", prior = TRUE, main = "Dual: Slope (Original)", dots_prior = list(col = "grey"), xlim = c(-1, 1))
  })
})

