half <- prior("normal", list(0, 1), list(0, Inf))

test_that("prior draws have the laws, the gates and the null priors of the model", {
  joint <- bt_gate_prior(c(a = .5, b = .5), rate = prior("beta", list(1, 3)))
  model <- bt_regression(bt_design(~ 0 + x + z, data.frame(x = 1:2, z = c(1, 0)), scale = FALSE), "y ~ dnorm(eta[1], 1)", list(y = 0),
                         list(mu_x = prior("normal", list(1, 2)), mu_z = half, tau = prior("beta", list(2, 1))),
                         list(mu_x = prior("point", list(0)), mu_z = prior("normal", list(-5, .1))))
  set.seed(1)
  out <- bt_prior_draws(model, 20000)
  expect_identical(colnames(out$values), names(model$priors))
  open <- out$gates[, model$groups[["mu_z"]]]
  expect_equal(mean(open), .5, tolerance = .03)
  expect_lt(max(out$values[!open, "mu_z"]), -4)
  expect_true(all(out$values[open, "mu_z"] > 0))
  expect_true(all(out$values[!out$gates[, model$groups[["mu_x"]]], "mu_x"] == 0))
  # One draw in every interval of equal probability
  expect_identical(sort(ceiling(out$values[, "tau"]^2 * 20000)), as.numeric(1:20000))
  expect_identical(dim(bt_prior_draws(model, 10, "tau")$gates), c(10L, 0L))
  expect_error(bt_prior_draws(model, 10, "other"), "coordinates", class = "bt_error")
})

test_that("a share of an SD in a model without gates has the prior of its product", {
  program <- bt_program()
  program$primitive("tau", half)
  share <- program$partition(c("a", "b"), c(1, 1), "part")
  node <- program$define(paste("tau * sqrt(", share[["a"]], ")"))
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node, "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors)
  out <- bt_with_seed(1, bt_program_law(model, program, node, "tau"))(.5)
  exact <- stats::integrate(function(v) 2 * stats::dnorm(.5 / sqrt(v)) / sqrt(v), 0, 1)$value
  expect_equal(out$density, exact, tolerance = 2e-3)
  expect_identical(out$atom, 0)
})

test_that("a share of an SD has the prior of its product", {
  program <- bt_program()
  program$primitive("tau", half, .8, "tau")
  parts <- bt_variance_allocation(program, random_variance_allocation("root", c("a", "b"), sd_source = random_sd_source("tau"), weights = c(1, 2),
                                                                      inclusion = list(b = .5), gate_action = "redistribute"),
                                  list(a = "sd", b = "sd"), function(node, id) list(node = "tau"))
  node <- function(id) parts[[id]]$sources[[1]]$node
  model <- bt_model(paste(c("model {", bt_program_code(program), paste0("y ~ dnorm(0, 1 / (1 + ", node("a"), "^2)) }")), collapse = "\n"),
                    list(y = 1), program$priors, nulls = program$nulls)
  law <- function(id, ...) bt_with_seed(1, bt_program_law(model, program, node(id), "tau", ...))
  # A share of a is Beta(1, 2), or one without b.
  product <- function(f, a, b) stats::integrate(function(v) f(sqrt(v)) * stats::dbeta(v, a, b), 0, 1, rel.tol = 1e-9)$value
  density <- function(at, m) 2 * stats::dnorm(at / m) / m
  above <- function(at, m) 2 * stats::pnorm(-at / m)
  for (at in c(.2, 1)) {
    out <- law("a")(at)
    expect_equal(out$density, .8 * (product(function(m) density(at, m), 1, 2) + density(at, 1)) / 2, tolerance = 2e-3)
    expect_equal(out$above, .8 * (product(function(m) above(at, m), 1, 2) + above(at, 1)) / 2, tolerance = 2e-3)
    expect_equal(out$below + out$above, 1)
    open <- law("b", open = names(model$gates), scale = 2)(at)
    expect_equal(open$density, product(function(m) density(at, 2 * m), 2, 1), tolerance = 6e-3)
  }
  expect_equal(law("a")(0)$atom, .2, tolerance = 1e-2)
  expect_equal(law("b")(0)$atom, 1 - .8 * .5, tolerance = 1e-2)
  square <- program$define("tau^2")
  expect_error(bt_program_law(model, program, square, "tau"), "not a multiple", class = "BayesTools_linear_target_unavailable")
  expect_error(bt_program_law(model, program, node("a"), "alloc1gate2"), "continuous prior", class = "BayesTools_linear_target_unavailable")
})
