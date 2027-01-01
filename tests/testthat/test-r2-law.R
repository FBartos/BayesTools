beta_law <- function(a, b, ...) prior("beta", list(a, b), ...)

test_that("one share of a budget has closed-form laws", {

  at <- c(0.05, 0.4, 2, 30)
  # r / (1 - r) for a uniform r, and a Beta(1, 2) share of it by integration
  value <- bt_r2_probability(beta_law(1, 1), at, scale = 2)
  odds  <- (at / 2)^2
  expect_equal(value$below, odds / (1 + odds))
  expect_equal(value$density, at / 2 / (1 + odds)^2)
  expect_equal(value$below + value$above, rep(1, 4))

  share <- function(at) vapply(at, function(x) {
    stats::integrate(function(b) stats::dbeta(b, 1, 2) * x^2 / (x^2 + b), 0, 1, rel.tol = 1e-10)$value
  }, 0)
  expect_equal(bt_r2_probability(beta_law(1, 1), at, list(beta_law(1, 2)))$below, share(at), tolerance = 1e-6)

  # numbers are fixed shares, and chained Beta shares are one Beta share
  expect_equal(bt_r2_probability(beta_law(1, 1), at, list(0.25)), bt_r2_probability(beta_law(1, 1), at, scale = 0.5))
  expect_equal(bt_r2_probability(beta_law(2, 1), at, list(beta_law(1, 2), beta_law(3, 1))),
               bt_r2_probability(beta_law(2, 1), at, list(beta_law(1, 3))))

  # the R-squared itself, and the realized one of a retained share
  inner <- c(0.1, 0.6, 0.9)
  expect_equal(bt_r2_probability(beta_law(2, 3), inner, quantity = "r2")$below, stats::pbeta(inner, 2, 3))
  realized <- vapply(inner, function(x) {
    stats::integrate(function(s) stats::dbeta(s, 2, 1) * stats::pbeta(x / (x + (1 - x) * s), 2, 3), 0, 1, rel.tol = 1e-10)$value
  }, 0)
  expect_equal(bt_r2_probability(beta_law(2, 3), inner, quantity = "r2", retained = beta_law(2, 1))$below, realized, tolerance = 1e-6)
})

test_that("laws of budget quantities agree with prior draws", {

  set.seed(1)
  n <- 4e5
  draw <- function(law) if (is.numeric(law)) rep(law, n) else bt_rng(law, n)
  cases <- list(
    list(total = beta_law(1, 1), shares = list(beta_law(1, 3), beta_law(1, 1), beta_law(1, 2))),
    list(total = beta_law(0.4, 0.7), shares = list(beta_law(0.3, 1.2), beta_law(0.6, 0.6))),
    list(total = beta_law(2, 2, list(0.2, 0.7)), shares = list(beta_law(1, 2), beta_law(2, 3, list(0.1, 0.9)))),
    list(total = prior("point", list(0.4)), shares = list(beta_law(1, 2), beta_law(2, 2)))
  )
  kernels <- list(
    sd      = list(function() 1, list(quantity = "sd")),
    single  = list(function() sample(c(-1, 1), n, TRUE), list(quantity = "coefficient")),
    exact   = list(function() { z <- matrix(stats::rnorm(3 * n), n); z[, 1L] / sqrt(rowSums(z^2)) },
                   list(quantity = "coefficient", dimension = 3)),
    normal  = list(function() stats::rnorm(n), list(quantity = "coefficient", kernel = "normal")),
    laplace = list(function() stats::rexp(n, sqrt(2)) * sample(c(-1, 1), n, TRUE),
                   list(quantity = "coefficient", kernel = "laplace"))
  )
  for (case in cases) {
    r <- draw(case$total)
    part <- Reduce(`*`, lapply(case$shares, draw))
    for (kernel in kernels) {
      x <- 1.3 * sqrt(part * r / (1 - r)) * kernel[[1L]]()
      at <- unname(stats::quantile(x, c(0.1, 0.4, 0.7, 0.95)))
      law <- do.call(bt_r2_probability, c(list(case$total, at, case$shares, scale = 1.3), kernel[[2L]]))
      below <- vapply(at, function(q) mean(x < q), 0)
      expect_lt(max(abs(law$below - below) / sqrt(below * (1 - below) / n)), 4.5)
      # the density is the slope of the probability
      h <- 0.01 * at
      ends <- do.call(bt_r2_probability, c(list(case$total, c(at - h, at + h), case$shares, scale = 1.3), kernel[[2L]]))$below
      expect_equal(law$density, (ends[5:8] - ends[1:4]) / (2 * h), tolerance = 0.01)
    }
  }
})

test_that("the density of a coefficient at zero has its limit", {

  shares <- list(beta_law(1, 2))
  density <- function(at, ...) bt_r2_probability(beta_law(1, 1), at, shares, quantity = "coefficient", ...)$density
  expect_identical(density(0), 0)
  expect_equal(density(0, dimension = 3), density(1e-5, dimension = 3), tolerance = 1e-3)
  expect_equal(density(0, kernel = "normal"), density(1e-5, kernel = "normal"), tolerance = 1e-3)
  expect_equal(density(0, kernel = "laplace"), density(1e-7, kernel = "laplace"), tolerance = 1e-3)
  half <- function(at) bt_r2_probability(beta_law(0.5, 2), at, shares, quantity = "coefficient")$density
  expect_equal(half(0), half(1e-5), tolerance = 1e-3)
  small <- bt_r2_probability(beta_law(1, 1), 0, list(beta_law(0.4, 2)), quantity = "coefficient", dimension = 2)
  expect_identical(small$density, Inf)
  expect_identical(small$below, 0.5)

  # An SD with one share of the order 1/2: with X ~ Beta(1/2, 1/2) and the
  # odds of a Beta(2, 1) total, the density at zero is 1/2.
  expect_equal(bt_r2_probability(beta_law(2, 1), 0, list(beta_law(0.5, 0.5)), scale = 2)$density, 0.25, tolerance = 1e-10)
  expect_equal(bt_r2_probability(beta_law(2, 1), 1e-5, list(beta_law(0.5, 0.5)), scale = 2)$density, 0.25, tolerance = 1e-3)
  expect_identical(bt_r2_probability(beta_law(2, 1), 0, shares)$density, 0)
  expect_identical(bt_r2_probability(beta_law(1, 1), 0, list(beta_law(0.4, 2)))$density, Inf)
  # The whole of a budget with the order 1/2, without any share
  expect_equal(bt_r2_probability(beta_law(0.5, 0.5), 0)$density, 2 / pi)
  expect_equal(bt_r2_probability(beta_law(0.5, 0.5), 0, quantity = "coefficient")$density, 1 / pi)

  closed <- bt_r2_probability(beta_law(1, 1), c(-1, 0, 1), list(0), quantity = "coefficient")
  expect_identical(closed$atom, c(0, 1, 0))
  expect_error(bt_r2_probability(beta_law(1, 1), 0.5, quantity = "tau"), class = "bt_ordinate_error")
})

test_that("one threshold has the law of several thresholds", {

  shares <- list(beta_law(1, 2), beta_law(2, 3, list(0.1, 0.9)))
  total  <- beta_law(2, 2, list(0.2, 0.7))
  at     <- c(-0.2, 0.05, 0.4)
  for (dimension in c(1, 3)) {
    law <- function(at) unlist(bt_r2_probability(total, at, shares, quantity = "coefficient", dimension = dimension)[1:3])
    expect_equal(unname(vapply(at, law, numeric(3))), unname(matrix(law(at), 3, byrow = TRUE)))
  }
})

test_that("averages over drawn shares agree with the integrated laws", {

  set.seed(2)
  n      <- 1e5
  total  <- beta_law(1, 2)
  whole  <- stats::rbeta(n, 2, 1)
  part   <- stats::rbeta(n, 1, 1)
  at     <- c(0.05, 0.3, 0.8)
  close  <- function(average, law) {
    expect_lt(max(abs(average$density - law$density) / average$error), 4)
    expect_lt(max(abs(average$below - law$below)), 0.005)
    expect_equal(average$below + average$above + average$atom, rep(1, length(at)))
  }
  close(bt_r2_average(total, at, whole * part, whole, quantity = "r2"),
        bt_r2_probability(total, at, list(beta_law(1, 1)), quantity = "r2", retained = beta_law(2, 1)))
  close(bt_r2_average(total, at, whole, scale = 2), bt_r2_probability(total, at, list(beta_law(2, 1)), scale = 2))

  # a closed part has the value zero
  half <- bt_r2_average(total, c(-1, 0, 0.3, 1), whole * rep(0:1, n / 2), quantity = "r2")
  expect_equal(half$atom, c(0, 0.5, 0, 0))
  expect_equal(half$above[1:2], c(1, 0.5))
  expect_equal(half$below[4], 1)
  expect_error(bt_r2_average(total, 0.5, c(0.5, 0.6), c(0.4, 0.7), quantity = "r2"), class = "bt_ordinate_error")
  # The limit of the density of an SD at zero is not computed.
  expect_identical(bt_r2_average(total, 0, whole)$density, NA_real_)
})

test_that("fixed totals and shares give atoms and exact transformations", {

  point <- function(x) prior("point", list(x))
  uniform <- beta_law(1, 1)
  # r = 1/2 fixes the variance ratio at one
  for (quantity in c("sd", "r2")) {
    at <- if (quantity == "sd") c(0.5, 1, 1.5) else c(0.2, 0.5, 0.8)
    law <- bt_r2_probability(point(0.5), at, quantity = quantity)
    expect_equal(law$atom, c(0, 1, 0))
    expect_equal(law$below, c(0, 0, 1))
    expect_equal(law$above, c(1, 0, 0))
  }
  law <- bt_r2_probability(point(0.5), c(-1, 0, 1), quantity = "coefficient", scale = 1)
  expect_equal(law$atom, c(0.5, 0, 0.5))
  expect_equal(law$below, c(0, 0.5, 0.5))

  # a fixed retained share maps r to r s / (1 - r + r s)
  at <- c(0.1, 0.5, 0.9)
  law <- bt_r2_probability(uniform, at, quantity = "r2", retained = point(0.5))
  expect_equal(law$below, at / (at + (1 - at) * 0.5), tolerance = 1e-6)
  expect_equal(law$density, 0.5 / (at + (1 - at) * 0.5)^2, tolerance = 1e-3)

  # Two fixed values fix the realized total at 1/3, of which the share is uniform.
  law <- bt_r2_probability(point(0.5), c(0.1, 0.25, 0.5), uniform, "r2", retained = point(0.5))
  expect_equal(law$below, c(0.3, 0.75, 1), tolerance = 1e-5)
  expect_equal(law$density, c(3, 3, 0), tolerance = 1e-3)
  expect_equal(bt_r2_probability(point(0.6), 0.6, quantity = "r2")$atom, 1)
  for (zero in list(bt_r2_probability(uniform, 0:1, quantity = "r2", retained = point(0)),
                    bt_r2_average(point(0), 0:1, c(0.2, 0.7), quantity = "r2"))) {
    expect_equal(zero$atom, c(1, 0))
    expect_equal(zero$below, c(0, 1))
  }

  # a fixed total with a truncated retained share: y = r s b / (1 - r + r s)
  at <- c(0.05, 0.15, 0.3)
  law <- bt_r2_probability(point(0.5), at, uniform, "r2", retained = beta_law(2, 1, list(0.3, 0.9)))
  below <- vapply(at, function(y) stats::integrate(function(s) pmin(1, y * (1 + s) / s) * 2 * s / (0.81 - 0.09), 0.3, 0.9, rel.tol = 1e-10)$value, 0)
  expect_equal(law$below, below, tolerance = 1e-5)

  # Thresholds that no value can reach, alone
  for (law in list(bt_r2_probability(point(0.5), 0.6, quantity = "r2", retained = uniform),
                   bt_r2_probability(beta_law(2, 2, list(0.1, 0.9)), 0.6, point(0.5), quantity = "r2"))) {
    expect_equal(law$below, 1)
    expect_equal(law$density, 0)
  }

  # draws of the shares give the probabilities of a fixed total, without a density
  law <- bt_r2_average(point(0.5), c(0.25, 0.5), c(0.2, 0.5, 1, 1), quantity = "r2")
  expect_equal(law$atom, c(0.25, 0.5))
  expect_equal(law$below, c(0.25, 0.5))
  expect_equal(law$above, c(0.5, 0))
  expect_true(all(is.na(law$density)))

  # a truncated total with a uniform share
  at <- c(0.2, 0.5, 1, 3)
  law <- bt_r2_probability(beta_law(1, 1, list(0.2, 1)), at, uniform)
  below <- vapply(at, function(x) stats::integrate(function(r) pmin(1, x^2 * (1 - r) / r) / 0.8, 0.2, 1, rel.tol = 1e-10)$value, 0)
  expect_equal(law$below, below, tolerance = 1e-5)

  # the density of a share is a power of small thresholds
  at <- 10^-c(16, 12, 8, 4)
  expect_equal(bt_r2_probability(uniform, at, beta_law(0.15, 0.85))$density * at^0.7, rep(0.3, 4), tolerance = 0.01)
})

test_that("the law of some random blocks of a term has their share", {
  design <- bt_design(~ x, data.frame(x = c(1, 2, 4, 0)))
  compile <- function(...) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(...), design, c(x = 1), list(a = "x", b = "x", c = "x"))
    function(leaves, at, ...) bt_r2_law(list(priors = p$priors), budget, leaves, ...)(at)$below
  }
  # Two of three equal blocks have a Beta(2, 1) share of the random half.
  law <- compile(total = prior("point", list(.5)))
  exact <- stats::integrate(function(s) 2 * s * pmin(1, .5 / s), 0, 1)$value
  expect_equal(law(2:3, .25), exact, tolerance = 1e-6)
  expect_equal(law(2:4, .25), .5, tolerance = 1e-6)
  expect_equal(law(2:3, sqrt(.5), quantity = "sd"), exact, tolerance = 1e-6)
  # The fixed part with one block: U + (1 - U) V with V ~ Beta(1, 2)
  exact <- stats::integrate(function(u) stats::pbeta((.6 - u) / (1 - u), 1, 2), 0, .6)$value
  expect_lt(abs(bt_with_seed(1, law(1:2, .3)) - exact), 4.5 * sqrt(exact * (1 - exact) / 5e4))
  # An extra share divides the whole budget under redistribution, too.
  half <- list(prior("point", list(.5)))
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(total = prior("beta", list(2, 3)), inclusion = list(x = 0), gate_action = "redistribute"),
                         design, c(x = 0), list(a = "x", b = "x"))
  expect_equal(bt_r2_law(list(priors = p$priors), budget, shares = half)(.2)$below, stats::pbeta(.4, 2, 3), tolerance = 1e-6)
})

test_that("the SD of several random blocks counts those that are included", {
  design <- bt_design(~ x, data.frame(x = c(1, 2, 4, 0)))
  # The blocks a, b and c divide half of a fixed total of 1/2, and a has a gate.
  law <- function(q, action = "remove", ...) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(total = prior("point", list(.5)), share = prior("point", list(.5)), gate_action = action,
                                       inclusion = list("sd(x | a)" = q)), design, c(x = 1), list(a = "x", b = "x", c = "x"))
    model <- list(priors = p$priors)
    id <- budget$leaves$id[2L]
    if (q > 0 && q < 1) model <- c(model, list(gates = stats::setNames(list(id), id), inclusion = stats::setNames(q, id)))
    function(leaves, at, ...) bt_with_seed(1, bt_r2_law(model, budget, leaves, ...)(at))
  }
  one <- stats::pbeta(.5, 1, 2)
  two <- stats::pbeta(.5, 2, 1)
  for (leaves in list(2:3, 3:2)) {
    expect_equal(law(1)(leaves, .5, quantity = "sd")$below, two, tolerance = 1e-6)
    expect_equal(law(0)(leaves, .5, quantity = "sd")$below, one, tolerance = 1e-6)
    expect_lt(abs(law(.5)(leaves, .5, quantity = "sd")$below - (one + two) / 2), 4.5 * .5 / sqrt(5e4))
    expect_equal(law(.5)(leaves, 0, quantity = "sd")$atom, 0)
  }
  # An extra share of zero keeps its point at zero.
  zero <- law(.5, "redistribute")(1:4, c(0, .25), shares = list(prior("point", list(0))))
  expect_equal(zero$atom, c(1, 0))
  expect_equal(zero$below, c(0, 1))
})
