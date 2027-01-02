half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
sum_sd <- function(x, k = 1.5) sqrt(x[, "a"]^2 + k^2 * x[, "b"]^2 - 2 * k * x[, "a"] * x[, "b"] * x[, "rho"])
sum_cor <- function(x, k = 1.5) (x[, "a"] * x[, "rho"] - k * x[, "b"]) / sum_sd(x, k)

test_that("the prior of a combined SD and its correlation equal a numerical integral", {
  laws <- list(a = half(.5), b = half(.5), rho = prior("uniform", list(-1, 1)))
  density <- function(x, sd) 2 * dnorm(x, 0, sd)
  # In polar coordinates of a and 1.5 b
  exact <- function(s) integrate(function(angle) vapply(angle, function(w) integrate(function(rho) {
    q <- sqrt(1 - rho * sin(2 * w))
    density(s * cos(w) / q, .5) * density(s * sin(w) / q, .75) * s / q^2 / 2
  }, -1, 1, rel.tol = 1e-8)$value, 0), 0, pi / 2, rel.tol = 1e-7)$value
  law <- bt_derived_law(sum_sd, laws)
  at <- c(.2, .5, 1, 2)
  expect_equal(law(at)$density, vapply(at, exact, 0), tolerance = .005)
  expect_equal(law(1)$below, integrate(function(s) vapply(s, exact, 0), 0, 1)$value, tolerance = .002)
  expect_equal(law(1)$below + law(1)$above, 1)
  expect_true(all(law(at)$error < .01 * law(at)$density))
  # Given rho the correlation increases in the ratio a / (1.5 b), which is half-Cauchy.
  exact <- function(r) integrate(function(rho) vapply(rho, function(z) {
    ratio <- uniroot(function(x) (x * z - 1) / sqrt(x^2 + 1 - 2 * x * z) - r, c(0, 1e7), tol = 1e-12)$root
    2 * dcauchy(ratio, 0, 1 / 1.5) * (ratio^2 + 1 - 2 * ratio * z)^1.5 / (ratio * (1 - z^2)) / 2
  }, 0), r, 1, rel.tol = 1e-6, subdivisions = 500)$value
  law <- bt_derived_law(sum_cor, laws)
  at <- c(-.9, -.5, 0, .5)
  expect_equal(law(at)$density, vapply(at, exact, 0), tolerance = .01)
})

test_that("points and undefined values have their probabilities", {
  spike <- function(sd) bt_mixture(list(half(sd), prior("point", list(0))))
  laws <- list(a = spike(.5), b = spike(.5), rho = prior("uniform", list(-1, 1)))
  both <- bt_derived_law(sum_sd, lapply(laws, function(law) if (inherits(law, "bt_mixture")) law$laws[[1L]] else law))
  law <- bt_derived_law(sum_sd, laws)
  expect_equal(law(0)$atom, .25)
  at <- c(.3, 1)
  expect_equal(law(at)$density, both(at)$density / 4 + dnorm(at, 0, .5) / 2 + dnorm(at, 0, .75) / 2, tolerance = .01)
  # Without the slope the correlation is undefined, without the intercept it is -1.
  law <- bt_derived_law(function(x) ifelse(x[, "b"] > 0, sum_cor(x), NaN), laws)
  expect_equal(law(-1)$atom, .5)
  expect_equal(law(2)$below, 1)
  expect_error(bt_derived_law(function(x) rep(NaN, nrow(x)), laws), class = "BayesTools_linear_target_unavailable")
  nodes <- attr(law, "nodes")
  expect_equal(sum(nodes$mass), 1)
  expect_equal(nodes$value[nodes$atom], -1)
  expect_equal(sum(nodes$mass[nodes$atom]), .5)
})

test_that("a quantity that turns along every coordinate has the density of its draws", {
  # The correlation of two level deviations of (1 + f * x | g) at x = 0 for three levels
  value <- function(x) {
    f <- cbind(rep(1, nrow(x)), 0) - 1.2 * x[, "r"] * cbind(x[, "p"], x[, "q"])
    h <- cbind(rep(-.5, nrow(x)), sqrt(.75)) - 1.2 * x[, "r"] * cbind(x[, "s"], x[, "p"])
    rowSums(f * h) / sqrt(rowSums(f^2) * rowSums(h^2))
  }
  law <- bt_derived_law(value, c(list(r = half(1)), lapply(c(p = 1, q = 1, s = 1), function(i) prior("normal", list(0, 1)))))
  set.seed(1)
  n <- 1e6
  draws <- value(cbind(r = abs(rnorm(n)), p = rnorm(n), q = rnorm(n), s = rnorm(n)))
  # Small SDs of the slopes concentrate the correlation at -.5.
  at <- c(-.9, -.3, 0, .7)
  share <- vapply(at, function(t) mean(abs(draws - t) < .02), 0)
  expect_lt(max(abs(vapply(at, function(t) diff(law(t + c(-.02, .02))$below), 0) - share) / sqrt(share / n)), 5)
  expect_lt(max(abs(law(at)$density / (share / .04) - 1)), .03)
})

test_that("the laws of derived nodes use the gates and aliases of a model", {
  program <- bt_program()
  program$primitive("tau", half(1))
  share <- program$partition(c("one", "x"), c(1, 1), "part")
  program$primitive("rho", prior("uniform", list(-1, 1)))
  one <- program$define(paste("tau * sqrt(", share[["one"]], ")"))
  x <- program$define(paste("tau * sqrt(", share[["x"]], ")"))
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 +", one, "^2 + rho *", x, ")) }")), collapse = "\n"),
                    list(y = 1), program$priors)
  value <- function(v) sqrt(v[[one]]^2 + v[[x]]^2 - 2 * v$rho * v[[one]] * v[[x]])
  law <- bt_node_law(model, program, c(one, x, "rho"), value)
  set.seed(1)
  n <- 1e6
  u <- runif(n)
  draws <- abs(rnorm(n)) * sqrt(1 - 2 * runif(n, -1, 1) * sqrt(u * (1 - u)))
  at <- c(.2, .7, 1.5)
  expect_lt(max(abs(law(at)$below - vapply(at, function(t) mean(draws < t), 0))), .003)
  expect_error(bt_node_law(model, program, "y", value), class = "BayesTools_linear_target_unavailable")
  states <- attr(law, "states")
  expect_equal(nrow(states$open), length(states$probability))
  expect_equal(sum(states$probability), 1)
})

test_that("a node law has the probabilities of joint gates and reads aliases", {
  normal <- prior("normal", list(0, 1))
  zero   <- prior("point", list(0))
  data   <- data.frame(x = 1:2, z = c(1, 0))
  model  <- bt_regression(bt_design(~ 0 + x + z, data, scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0), list(mu_x = normal, mu_z = normal),
                          list(mu_x = zero, mu_z = zero), gate_prior = bt_gate_prior(c(x = .5, z = .5), rate = prior("beta", list(1, 3))))
  program <- list(expressions = list(both = quote(coefficient1 + coefficient2)))
  # With a rate q of Beta(1, 3), E(q) = 1/4 and E(q^2) = 1/10.
  one  <- bt_node_law(model, program, "coefficient1", function(v) v$coefficient1, draws = 4096)(0)
  expect_equal(one[c("below", "above", "atom")], list(below = .125, above = .125, atom = .75), tolerance = 1e-6)
  expect_equal(one$density, stats::dnorm(0) / 4, tolerance = 1e-4)
  both <- bt_node_law(model, program, "both", function(v) v$both, draws = 4096)(0)
  expect_equal(both[c("below", "above", "atom")], list(below = .2, above = .2, atom = .6), tolerance = 1e-3)
  expect_equal(both$density, .3 * stats::dnorm(0) + .1 * stats::dnorm(0) / sqrt(2), tolerance = 2e-3)
  # The states of many gates are drawn, and the error has the variance of their proportions.
  ids   <- paste0("v", 1:11)
  wide  <- as.data.frame(matrix(seq_len(22) %% 5, 2, dimnames = list(NULL, ids)))
  names <- paste0("mu_", ids)
  many  <- bt_regression(bt_design(stats::reformulate(c("0", ids)), wide, scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0),
                         stats::setNames(rep(list(prior("normal", list(0, 1), prior_weights = 2)), 11), names),
                         stats::setNames(rep(list(prior("point", list(0), prior_weights = 98)), 11), names))
  coordinates <- paste0("coefficient", 1:11)
  out <- bt_with_seed(1, bt_node_law(many, list(expressions = list(sum = str2lang(paste(coordinates, collapse = " + ")))), "sum", function(v) v$sum, draws = 1024))(0)
  expect_gt(out$tail_error, sqrt(.8 * .2 / 1e5) * .9)
  expect_lt(abs(out$atom - .98^11), 4 * out$tail_error)
  # An alias and its coordinate have one value.
  shared <- bt_regression(bt_design(~ x, data, scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0),
                          list(mu_intercept = prior("uniform", list(1, 3)), mu_x = normal), aliases = c(k = "mu_intercept"))
  ratio <- bt_node_law(shared, list(expressions = list(ratio = quote(coefficient1 * coefficient2 / k))), "ratio", function(v) v$ratio, draws = 2048)
  expect_equal(ratio(c(-1, .5))$below, stats::pnorm(c(-1, .5)), tolerance = 1e-3)
  same <- bt_node_law(shared, list(expressions = list(same = quote(coefficient1 - k))), "same", function(v) v$same, draws = 2048)
  expect_identical(same(0)$atom, 1)
})

test_that("a node law takes coordinates of the design and a scale that cancels", {
  program <- bt_program()
  program$primitive("slope", prior("normal", list(.5, 1)))
  program$primitive("s", half(1))
  program$primitive("scale", half(3))
  top <- program$define("slope * scale")
  bottom <- program$define("scale * sqrt(1 + s * s)")
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(", top, ", 1 /", bottom, "^2) }")), collapse = "\n"), list(y = 1), program$priors)
  value <- function(v) v[[top]] / v[[bottom]]
  # A design calls its first coordinate coefficient1.
  named <- list(expressions = lapply(program$expressions, function(x) do.call(substitute, list(x, list(slope = quote(coefficient1))))))
  design <- as.list.environment(model, all.names = TRUE)
  design$design <- list(ids = "slope")
  class(design) <- class(model)
  at <- c(-.5, .2, 1)
  truth <- vapply(at, function(t) stats::integrate(function(s) 2 * stats::dnorm(s) * stats::pnorm(t * sqrt(1 + s^2), .5), 0, Inf)$value, 0)
  for (law in list(bt_node_law(model, program, c(top, bottom), value, constant = c(scale = 1)),
                   bt_node_law(design, named, c(top, bottom), value, constant = c(scale = 2)))) {
    expect_equal(law(at)$below, truth, tolerance = 1e-3)
  }
  expect_error(bt_node_law(model, program, c(top, bottom), value, constant = 1), "Name the finite values", class = "bt_invalid_model")
})

test_that("turning points within a cell of the grid are found", {

  normal <- prior("normal", list(0, 1))
  for (a in c(.05, .1, .2, .3, .5)) {
    law   <- bt_with_seed(1, bt_derived_law(function(x) x[, "a"]^3 - a^2 * x[, "a"], list(a = normal), draws = 2048))
    at    <- c(0, a^3 / 4)
    roots <- vapply(at, function(t) sort(Re(polyroot(c(-t, -a^2, 0, 1)))), numeric(3))
    exact <- colSums(stats::dnorm(roots) / abs(3 * roots^2 - a^2))
    out   <- law(at)
    expect_lt(max(abs(out$density / exact - 1)), .001)
    expect_lt(max(abs(out$below - colSums(c(1, -1, 1) * stats::pnorm(roots)))), 1e-4)
  }
})

test_that("a quantity that hardly varies under its prior is no point", {

  half <- prior("normal", list(0, .1), list(0, Inf))
  rho  <- function(x) -2500 * x[, "b"] / sqrt(x[, "a"]^2 + 2500^2 * x[, "b"]^2)
  laws <- list(a = list(laws = list(prior("point", list(0)), half), probability = c(.5, .5)), b = prior("point", list(.5)))
  law  <- bt_with_seed(1, bt_derived_law(rho, laws, draws = 2048))
  out  <- law(-1)
  expect_equal(out$atom, .5)
  expect_equal(out$above, .5, tolerance = 1e-3)
  expect_equal(attr(law, "constant")(cbind(a = c(0, .001, .1, 0), b = .5)), c(-1, NA, NA, -1))
  # two levels of three under mean-difference contrasts
  level <- function(x) -.5 * (x[, "a"]^2 + 0 * x[, "b"]) / (x[, "a"]^2 + 0 * x[, "b"])
  expect_equal(attr(bt_derived_law(level, list(a = half, b = half), draws = 2048), "constant")(cbind(a = 1, b = 2)), -.5)
  tiny <- function(x) 1 + 1e-17 * x[, "a"]^6
  expect_error(bt_derived_law(tiny, list(a = prior("normal", list(0, 1e-3))), draws = 2048), "rounding error", class = "BayesTools_linear_target_unavailable")
})

test_that("a quantity that only jumps has several points", {

  unit <- prior("uniform", list(0, 1))
  law  <- bt_with_seed(1, bt_derived_law(function(x) ifelse(x[, "u"] < .3, -1, 1), list(u = unit), draws = 4096))
  out  <- law(c(-2, -1, 0, 1))
  expect_equal(out$density, numeric(4))
  expect_lt(max(abs(out$below - c(0, 0, .3, .3))), .005)
  expect_lt(max(abs(out$atom - c(0, .3, 0, .7))), .005)
  expect_equal(out$below + out$atom + out$above, rep(1, 4))
  expect_lt(max(out$tail_error), .005)
  nodes <- attr(law, "nodes")
  expect_true(all(nodes$atom))
  expect_lt(abs(sum(nodes$mass * nodes$value) - .4), .01)
  # The sign of a constant next to a state with a density
  state <- bt_with_seed(1, bt_derived_law(function(x) ifelse(x[, "u"] < .5, -1, 1) * (.5 + x[, "b"]),
    list(u = unit, b = list(laws = list(prior("point", list(0)), prior("normal", list(0, 1))), probability = c(.5, .5))), draws = 8192))
  out <- state(c(-.5, 0))
  expect_lt(max(abs(out$atom - c(.25, 0))), .01)
  expect_lt(abs(out$below[2] - .5), .01)
  expect_lt(abs(out$density[2] - .5 * stats::dnorm(-.5)), .01)
})

test_that("a coordinate that only changes the sign has no lines", {
  law <- bt_derived_law(function(x) ifelse(x[, "u"] < .3, -1, 1) * x[, "a"], list(u = prior("uniform", list(0, 1)), a = prior("normal", list(.5, 1))))
  at <- c(-1, 0, .7)
  expect_equal(law(at)$density, .3 * dnorm(-at, .5) + .7 * dnorm(at, .5), tolerance = .01)
  expect_equal(law(at)$below, .3 * pnorm(at, -.5) + .7 * pnorm(at, .5), tolerance = .01)
})

test_that("one coordinate gives the exact law, also at a node of the grid and at a turning point", {
  normal <- prior("normal", list(0, 1))
  law <- bt_derived_law(function(x) x[, "a"], list(a = normal))
  at <- c(-2, 0, 1)
  expect_equal(law(at)$density, dnorm(at), tolerance = 1e-6)
  expect_equal(law(at)$below, pnorm(at), tolerance = 1e-9)
  square <- bt_derived_law(function(x) x[, "a"]^2, list(a = normal))(.01)
  expect_equal(c(square$density, square$below), c(dchisq(.01, 1), pchisq(.01, 1)), tolerance = 1e-6)
  # Both roots lie in one cell of the grid.
  turn <- bt_derived_law(function(x) (x[, "a"] - .3)^2, list(a = normal))(1e-4)
  expect_equal(c(turn$density, turn$below), c((dnorm(.31) + dnorm(.29)) / .02, pnorm(.31) - pnorm(.29)), tolerance = 1e-6)
  # S^2 is linear in the correlation
  sd <- bt_derived_law(function(x) sqrt(1 - .96 * x[, "rho"]), list(rho = prior("uniform", list(-1, 1))))
  at <- c(.999, 1, 1.001)
  expect_equal(sd(at)$density, at / .96, tolerance = 1e-6)
})

test_that("the error of a law covers the distance to the exact one in many coordinates", {
  laws <- stats::setNames(rep(list(prior("normal", list(0, 1))), 12L), letters[1:12])
  z <- vapply(1:6, function(seed) {
    law <- bt_with_seed(seed, bt_derived_law(rowSums, laws, draws = 1024))(-2)
    c((law$density - dnorm(-2, 0, sqrt(12))) / law$error, (law$below - pnorm(-2, 0, sqrt(12))) / law$tail_error)
  }, numeric(2L))
  expect_lt(max(abs(z)), 4.5)
  expect_lt(max(abs(rowMeans(z))), 1.7)
  # A coordinate can have many states with few points each.
  spike <- bt_mixture(list(prior("normal", list(0, 1)), prior("point", list(0))))
  laws[] <- list(spike)
  law <- bt_with_seed(1, bt_derived_law(rowSums, laws[1:5], draws = 2048))(1)
  exact <- sum(stats::dbinom(1:5, 5, .5) * pnorm(1, 0, sqrt(1:5), lower.tail = FALSE))
  expect_lt(abs(law$above - exact), 4.5 * law$tail_error)
  expect_lt(law$tail_error, .03 * exact)
})

test_that("a quantity with points or gaps inside a state and wrong states are refused", {
  laws <- list(a = prior("normal", list(0, 1)))
  refuse <- function(value, states = NULL, class = "BayesTools_linear_target_unavailable") expect_error(bt_derived_law(value, laws, states), class = class)
  refuse(function(x) pmax(0, x[, "a"]))
  refuse(function(x) ifelse(x[, "a"] > 0, x[, "a"], NaN))
  for (component in c(0, 1.5, 2, NA)) refuse(function(x) x[, "a"], list(component = matrix(component), probability = 1), "bt_error")
})

test_that("a jump close to an end of a prior leaves two points", {
  for (law in list(prior("uniform", list(0, 1)), prior("beta", list(.5, .5)), prior("beta", list(1, 100)))) for (seed in 1:2) {
    for (low in c(TRUE, FALSE)) {
      u <- if (low) law else prior("beta", if (law$distribution == "uniform") list(1, 1) else list(law$parameters[[2L]], law$parameters[[1L]]))
      g <- function(x) ifelse(if (low) x[, "u"] < .01 else x[, "u"] > .99, -1, 1)
      value <- bt_with_seed(seed, bt_derived_law(g, list(u = u)))(c(-1, 0, 1))
      expect_lt(max(abs(value$atom - c(bt_cdf(law, .01), 0, 1 - bt_cdf(law, .01)))), .002)
    }
  }
})

test_that("states without a value do not count in the simulation error", {
  ids <- paste0("v", 1:11)
  data <- as.data.frame(matrix(seq_len(22) %% 5, 2, dimnames = list(NULL, ids)))
  priors <- function(at, weight) stats::setNames(rep(list(prior("point", list(at), prior_weights = weight)), 11), paste0("mu_", ids))
  model <- bt_regression(bt_design(stats::reformulate(c("0", ids)), data, scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0), priors(1, 2), priors(0, 98))
  sum <- list(expressions = list(sum = str2lang(paste0("coefficient", 1:11, collapse = " + "))))
  # the number of other terms, in models with the first one
  others <- function(values) ifelse(values$coefficient1 == 1, values$sum - 1, NaN)
  for (seed in 1:3) {
    states <- bt_with_seed(seed, .gate_states(model, ids))
    n <- base::sum(states$probability[states$open[, 1L]]) * states$draws
    none <- bt_with_seed(seed, bt_node_law(model, sum, c("sum", "coefficient1"), others, draws = 1024))(0)
    expect_lt(abs(none$atom - .98^10), 4 * none$tail_error)
    expect_equal(none$tail_error, sqrt(none$atom * (1 - none$atom) / n), tolerance = .05)
  }
})
