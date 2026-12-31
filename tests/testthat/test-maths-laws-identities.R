test_that("scalar laws retain the requested truncation endpoints", {
  check <- function(family, parameters, bounds) {
    law <- prior(family, parameters, as.list(bounds))
    expect_identical(c(law$lower, law$upper), bounds)
  }
  check("moment", list(location = .2, tau = .5, order = 2), c(-1.1, 2.4))
  check("invmoment", list(location = .2, tau = .5, order = 2, df = 3), c(-1.1, 2.4))
  check("invchi", list(1.2, 5), c(.3, 3))
  check("betaprime", list(2, 3, 2), c(.2, 6))
})

test_that("each pair of component laws receives its own product mass", {
  spike <- prior("point", list(0), prior_weights = 2)
  slab <- prior("uniform", list(1, 3), prior_weights = 5)
  first <- bt_mixture(list(spike, spike, slab, prior("point", list(4))))
  second <- bt_mixture(list(spike, slab))
  cases <- bt_components(list(first, second))

  # In these mixtures the lower endpoint identifies each distinct law.
  pair <- function(z) paste(z$laws[[1]]$lower, z$laws[[2]]$lower, sep = ",")
  mass <- tapply(vapply(cases, function(z) z$probability, 0), vapply(cases, pair, ""), sum)
  # The repeated spike has weight 4 out of 10 in the first mixture.
  keys <- c("0,0", "0,1", "1,0", "1,1", "4,0", "4,1")
  expect_equal(as.numeric(mass[keys]), c(8, 20, 10, 25, 2, 5) / 70)
})

test_that("curve quartiles interpolate cumulative trapezoid areas in x order", {
  triangle <- data.frame(x = c(2, 0, 1), y = c(0, 0, 1))
  # Each unit interval has half the mass, spread uniformly within it.
  expect_identical(.bt_curve_quantiles(triangle, c(.25, .5, .75)), c(.5, 1, 1.5))
})
