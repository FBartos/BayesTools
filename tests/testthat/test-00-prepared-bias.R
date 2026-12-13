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
