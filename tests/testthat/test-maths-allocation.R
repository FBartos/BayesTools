test_that("a heterogeneous autoregression reproduces dense observation covariance", {
  Z <- cbind(one = 1, x = c(-1, 0, 2, 1), z = c(1, 3, 0, -2))
  G <- outer(c(1, 1, 2, 2), c(1, 1, 2, 2), "==") * 1
  plan <- bt_covariance(Z, G, "har")
  draws <- cbind(share1 = .2, share2 = .375, correlation = -.4)
  R <- toeplitz(c(1, -.4, .16))
  D <- diag(sqrt(3 * c(.2, .3, .5)))
  dense <- G * (Z %*% D %*% R %*% D %*% t(Z))
  weights <- bt_covariance_at(plan, draws)$weights
  expect_equal(Reduce("+", Map("*", plan$kernels, weights[1, ])), dense, tolerance = 1e-12)

  p <- bt_program()
  nodes <- bt_correlation_factor(p, plan, "a")
  values <- bt_program_values(p, cbind(acorrelation = -.4))
  L <- matrix(vapply(nodes, function(id) if (id == "0") 0 else values[[id]], 0), 3)
  expect_equal(L, t(chol(R)), tolerance = 1e-12)
})

test_that("redistribution precedes a nested split of mean variance", {
  p <- bt_program()
  parent <- random_variance_allocation("root", c("a", "b", "c"), inclusion = list(a = .5),
                                       gate_action = "redistribute")
  child <- random_variance_allocation("inner", "b", parent = allocation_ref("root", "b"),
                                     target = "sd_component", scale = "mean_variance")
  parts <- bt_variance_allocation(p, list(parent, child), list(a = "s", b = c("x", "y", "x"), c = "s"),
                                  function(node, id) list(node = "tau"))
  values <- bt_program_values(p, cbind(tau = 2, alloc1part1 = .5, alloc1part2 = .25,
                                        alloc1gate1 = 0, alloc2part1 = .3))
  variance <- function(key) vapply(parts[[key]]$sources, function(x) values[[x$node]]^2, 0)
  # b and c divide four in the ratio 1:3. The two distinct SDs of b
  # divide two in the ratio 3:7 and x is used twice.
  expect_equal(c(variance("a"), variance("b"), variance("c")), c(0, .6, 1.4, .6, 3))
})

test_that("diluted configuration probabilities integrate one shared rate", {
  x <- c(-2, -1, 0, 0, 1, 2)
  z <- c(-2, 0, -1, 2, 1, 0)
  X <- cbind(base = 1, x = x, z = z)
  weight <- bt_gate_dilution(X, colnames(X), list(x = "x", z = "z"), c("x", "z"), 2, base = "base")
  prior_g <- bt_gate_prior(c(x = .4, z = .4, total = .7), prior("beta", list(2, 3)),
                           "total", required = TRUE, weight = weight)
  states <- as.matrix(expand.grid(x = 0:1, z = 0:1, total = 0:1))
  mass <- vapply(1:2, function(k) {
    integrate(function(p) dbeta(p, 2, 3) * p^k * (1 - p)^(2 - k), 0, 1)$value
  }, 0)
  both <- mass[2] * det(cor(cbind(x, z)))^2
  target <- c(.3, 0, 0, 0, 0, .7 * c(mass[1], mass[1], both) / (2 * mass[1] + both))
  expect_equal(bt_gate_probability(prior_g, states), target, tolerance = 1e-11)
})

test_that("exact coefficients give the assigned variance on expanded training rows", {
  d <- bt_design(~ f + x, data.frame(f = factor(c("a", "b", "c", "a")), x = 1:4), contrast = "treatment")
  p <- bt_program()
  w <- c(1, 3, 2, 2)
  b <- bt_r2_budget(p, prior_R2(), d, c(f = 1, x = 1), weights = w)
  ids <- bt_r2_coefficients(p, b, "f", scale = 2)
  v <- bt_program_values(p, cbind(budgetTotal = .4, amount1 = .3, coefficient2 = -.8, coefficient3 = 1.1))
  signal <- d$matrix[rep(1:4, w), d$terms == "f"] %*% vapply(ids, function(id) v[[id]], 0)
  expect_equal(mean((signal - mean(signal))^2), 4 * .3 * .4 / .6, tolerance = 1e-11)
  result <- bt_r2_draws(b, v, matrix(TRUE, 1, 0))
  expect_equal(unname(result$total * result$shares[, "f"]), .12)
})

test_that("a retained share gives the same density as conditioning on the total", {
  # For r ~ Beta(2, 1) and independent uniform retained S, the whole
  # realized fraction is r*S/(1-r+r*S). Integrate S out first.
  q <- c(.15, .45)
  below <- vapply(q, function(t) {
    t^2 + integrate(function(r) 2 * r * t * (1 - r) / (r * (1 - t)), t, 1)$value
  }, 0)
  density <- vapply(q, function(t) {
    integrate(function(r) 2 * (1 - r) / (1 - t)^2, t, 1)$value
  }, 0)
  law <- bt_r2_probability(prior("beta", list(2, 1)), q, quantity = "r2",
                           retained = prior("beta", list(1, 1)))
  expect_equal(law$below, below, tolerance = 5e-5)
  expect_equal(law$density, density, tolerance = 5e-5)

  # Paired shares of the original budget. For a uniform total the CDF
  # is the length of the interval of totals below the threshold.
  B <- c(.3, .45, .6)
  S <- c(.4, .7, .8)
  cdf <- function(t) mean(vapply(seq_along(B), function(i) {
    uniroot(function(r) r * B[i] / (1 - r + r * S[i]) - t, 0:1, tol = 1e-13)$root
  }, 0))
  average <- bt_r2_average(prior("beta", list(1, 1)), .2, B, S, "r2")
  expect_equal(average$density, (cdf(.20001) - cdf(.19999)) / .00002, tolerance = 1e-7)
})
