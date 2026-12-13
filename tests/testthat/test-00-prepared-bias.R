skip_if_not_test_profile("unit")

test_that("a bias panel contains only display values and replays bare and overlaid curves", {

  x <- seq(0, 1, length.out = 6L)
  curve <- list(x = x, y = x / 2, y_lCI = x / 2 - .2, y_uCI = x / 2 + .2,
                samples = matrix(1, 200L, 3L), call = quote(density(x)))
  attr(curve, "x_range") <- range(x)
  attr(curve, "y_range") <- range(curve$y_lCI, curve$y_uCI)
  for(prior in list(NULL, curve)){
    panel <- .bias_plot_data("pet_peese", curve, prior, FALSE, NULL, NULL,
                             NULL, list(), list())
    expect_identical(names(panel$posterior), c("x", "y", "y_lCI", "y_uCI"))
    panel <- unserialize(serialize(panel, NULL))
    grDevices::pdf(NULL)
    expect_invisible(draw_bias_plot(panel))
    grDevices::dev.off()
    layers <- ggplot2::ggplot_build(draw_bias_plot(panel, "ggplot", col = "blue"))$data
    expect_length(layers, if(is.null(prior)) 2L else 4L)
    expect_identical(layers[[length(layers)]]$y, curve$y)
    bad <- panel
    bad$posterior$x <- bad$posterior$x[-1L]
    expect_error(draw_bias_plot(bad), "Invalid prepared")
    bad <- panel
    bad$style$main <- function() "not portable"
    expect_error(draw_bias_plot(bad), class = "BayesTools_plot_condition")
    bad <- panel
    bad$version <- 2L
    expect_error(draw_bias_plot(bad), "Expected bias plot data")
  }
})


test_that("a weight prior can have an infinite mean and a finite interval", {
  heavy <- prior_weightfunction("one-sided", .05, wf_independent(prior("t", list(0, .5, 30)), "log_omega"))
  prior_curve <- .weightfunction_overlay(list(heavy), c(0, 1), 1000L, 10000L)
  posterior <- .weightfunction_posterior_curve(cbind(1, c(.3, .7)), c(0, .05, 1), 1000L)
  panel <- .bias_plot_data("weightfunction", posterior, prior_curve, FALSE, NULL, NULL,
                           NULL, list(), list())
  expect_identical(panel$prior$y, c(1, 1, Inf, Inf))
  expect_invisible(validate_bias_plot_data(panel))
  expect_s3_class(draw_bias_plot(panel, "ggplot"), "ggplot")
  panel$posterior$y[1L] <- Inf
  expect_error(validate_bias_plot_data(panel), class = "BayesTools_plot_condition")
})

test_that("a blocked line keeps the transformed quantiles across the last partial block", {
  draws <- cbind(mu = sin(1:1050), PET = (1:1050) / 1000, PEESE = cos(1:1050))
  grid <- seq(0, .8, length.out = 501L)
  line <- .petpeese_line_summary_from_samples(draws, grid, "exp", NULL, "negative", keep_samples = FALSE)
  expect_null(line$samples)
  for(i in c(1L, 499L, 500L, 501L)){
    se <- grid[i]
    values <- exp(draws[, "mu"] - draws[, "PET"] * se - draws[, "PEESE"] * se^2)
    expect_equal(c(line$lCI[i], line$median[i], line$uCI[i]),
                 harrell_davis_quantile(values, c(.025, .5, .975)), tolerance = 1e-5)
  }
})


test_that("a vectorized PET transformation retains each standard error as a separate column", {
  draws <- cbind(mu = c(0, .2, .5), PET = c(.1, .2, .3), PEESE = c(.05, 0, .1))
  grid <- c(0, .1, .6, 1)
  transform <- list(fun = function(x, k) k * as.numeric(x),
                    inv = function(x, k) x / k, jac = function(x, k) k)
  for(method in c("harrell_davis", "empirical")){
    actual <- .petpeese_line_summary_from_samples(draws, grid, transform, list(k = 2),
                                                   quantile_method = method)
    expected <- .petpeese_line_summary_from_samples(draws, grid, "lin", list(a = 0, b = 2),
                                                     quantile_method = method)
    expect_equal(actual, expected)
    expect_identical(dim(actual$samples), c(3L, 4L))
  }
  for(fun in list(function(x) 1, function(x) t(x))){
    transform$fun <- fun
    expect_error(.petpeese_line_summary_from_samples(draws, grid, transform, NULL),
                 class = "BayesTools_invalid_request")
  }
})
