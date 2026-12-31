test_that("a shared rate and intercept projection both affect dilution", {
  X <- cbind(base = 1, x = c(-1, 0, 1, 1, 2, 3), z = c(-2, 0, -1, 2, 1, 0))
  weight <- bt_gate_dilution(X, colnames(X), list(x = "x", z = "z"),
                             c("x", "z"), 2, base = "base")
  joint <- bt_gate_prior(c(x = 1/3, z = 1/3), prior("beta", list(2, 4)),
                         required = TRUE, weight = weight)
  states <- as.matrix(expand.grid(x = 0:1, z = 0:1))
  # Integrating p^2 and p(1-p) gives odds 3/4 for both versus one
  # specific singleton. The centered correlation is 1/2.
  both <- (3/4) * (1 - (1/2)^2)^2
  expect_equal(bt_gate_probability(joint, states), c(0, 1, 1, both) / (2 + both))
})

test_that("a uniform retained share can give a nonuniform realized fraction", {
  # For total r above q, the event requires S < q(1-r)/(r(1-q)).
  # Integrating against 3r^2 gives q^3 + q(1-q)(1+2q)/2.
  q <- c(.15, .45)
  law <- bt_r2_probability(prior("beta", list(3, 1)), q, quantity = "r2",
                           retained = prior("beta", list(1, 1)))
  expect_equal(law$below, q * (1 + q) / 2, tolerance = 5e-5)
  expect_equal(law$density, .5 + q, tolerance = 5e-5)
})
