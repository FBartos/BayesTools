skip_if_not_test_profile("unit")

test_that("curve labels are inert plotmath expressions throughout layered rendering", {

  curve <- list(x = c(-1, 0, 1), y = c(0, 1, 0), continuous_mass = 1,
                atoms = data.frame(x = numeric(), mass = numeric()), reflected = FALSE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for(levels in list(NULL, c("one", "two"))){
    curves <- if(is.null(levels)) list(curve) else list(curve, curve)
    for(priors in list(NULL, curves)){
      plot <- draw_density_curves(curves, priors = priors, levels = levels, plot_type = "ggplot",
                                  main = bquote(mu[1]), xlab = bquote(tau^2), ylab = expression(f(x)))
      expect_identical(plot$labels$title, expression(mu[1]))
      expect_identical(plot$scales$get_scales("x")$name, expression(tau^2))
      expect_identical(plot$scales$get_scales("y")$name, expression(f(x)))
      expect_invisible(draw_density_curves(curves, priors = priors, levels = levels,
                                          main = expression(mu[1]), xlab = bquote(tau^2),
                                          ylab = bquote(f(x))))
    }
  }
})
