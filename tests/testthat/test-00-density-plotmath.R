skip_if_not_test_profile("unit")

test_that("ordered overlay colours follow fitted levels even when prior curves coincide", {

  curve <- posterior_curve(density = list(x = c(-1, 0, 1), y = c(0, 1, 0)))
  palette <- c("red", "green4")
  for(selected in list(1:2, 2:1, 2L)){
    curves <- rep(list(curve), length(selected))
    plot <- draw_density_curves(curves, priors = curves, levels = c("mid", "hi"),
                                selected = selected, ordered = TRUE, col = palette, plot_type = "ggplot")
    data <- ggplot2::ggplot_build(plot)$data
    expect_length(data, length(selected) + 1L)
    for(i in seq_along(selected)){
      expect_identical(unique(data[[i]]$colour), palette[selected[i]])
      expect_identical(unique(data[[i]]$linetype), 2)
    }
    expect_setequal(unique(data[[length(data)]]$colour), palette[selected])
  }
  expect_error(draw_density_curves(list(curve), ordered = TRUE), class = "BayesTools_invalid_request")
})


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


test_that("a common spike is shared only on request and only with equal mass", {

  curve <- function(mass) {
    posterior_curve(atoms = data.frame(x = 0, mass = mass),
                    density = list(x = c(-1, 0, 1), y = c(0, 1 - mass, 0)))
  }
  markers <- function(mass, ...) {
    plot <- draw_density_curves(lapply(mass, curve), levels = c("a", "b"),
                                plot_type = "ggplot", col = c("red", "green4"), ...)
    segments <- Filter(function(x) "xend" %in% names(x), ggplot2::ggplot_build(plot)$data)
    unlist(lapply(segments, "[[", "colour"), use.names = FALSE)
  }
  expect_length(markers(c(.2, .2)), 1L)
  expect_identical(markers(c(.2, .2), share_atoms = FALSE), c("red", "green4"))
  expect_identical(markers(c(.2, .3)), c("red", "green4"))
})
