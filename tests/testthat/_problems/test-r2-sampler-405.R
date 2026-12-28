# Extracted from test-r2-sampler.R:405

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "BayesTools", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
set.seed(4)
n <- 40
d <- data.frame(x = stats::rnorm(n), w = stats::rnorm(n))
g <- rep(1:8, 5)
design <- bt_design(bt_expand_smooths(~ s(x, k = 5) + w), d)
parts <- c("linear(s(x, k = 5))", "smooth(s(x, k = 5))")
y <- .5 * d$x + sin(2 * d$x) + .3 * d$w + stats::rnorm(8, 0, .5)[g] + stats::rnorm(n)
declare <- function(action, p1, p2) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, .5))))
    terms <- stats::setNames(c(p1, p2, .5), c(parts, "w"))
    budget <- bt_r2_budget(p, bt_r2(gate_action = action, inclusion = if (p1 < 1) .5), design, terms, list(g = "random_intercept"), smooths = parts[2])
    p$primitive("intercept", prior("normal", list(0, 2)))
    coefficients <- c(p$define("coefficient1"), unlist(lapply(names(terms), function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
    sd <- bt_r2_sds(p, budget, "random_intercept", "g", 1, scale = "sigma")
    bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gate_prior = joint, gaussian = list(
      likelihood = bt_gaussian(design, y, random = list(g = list(Z = design$matrix[, 1, drop = FALSE], group = g))), coefficients = coefficients,
      sd = "sigma", loadings = list(g = matrix(sd$relative))))
    model <- bind()
    joint <- bt_r2_gate_prior(model, budget)
    list(program = p, budget = budget, model = if (is.null(joint)) model else bind(joint))
  }
draw <- function(case, n = 1e5) {
    draws <- bt_with_seed(1, bt_prior_draws(case$model, n))
    bt_r2_draws(case$budget, bt_program_values(case$program, draws$values, design), draws$gates)
  }
case <- declare("remove", 1, 1)
expect_identical(case$budget$units, c("s(x, k = 5)", "w", "random_intercept"))
shares <- draw(declare("redistribute", 1, 1))
both <- rowSums(shares$variance[, 1:2]) / rowSums(shares$variance)
within <- shares$variance[, 1] / rowSums(shares$variance[, 1:2])
expect_lt(abs(mean(within) - .5), .005)
expect_lt(max(abs(stats::quantile(within, 1:9 / 10) - 1:9 / 10)), .01)
open <- shares$variance[, 3] > 0
expect_lt(max(abs(c(mean(both[open]) - 1 / 3, mean(both[!open]) - 1 / 2))), .005)
for (action in c("remove", "redistribute")) for (probability in list(c(.5, .5), c(1, .5), c(0, 1))) {
    case <- declare(action, probability[1], probability[2])
    r <- draw(case)
    for (leaf in which(case$budget$leaves$probability > 0)) {
      own <- r$variance[, match(leaf, which(case$budget$leaves$probability > 0))] / (1 + rowSums(r$variance))
      law <- bt_r2_law(case$model, case$budget, leaf)(c(.05, .2, .6))
      expect_lt(max(abs(vapply(c(.05, .2, .6), function(a) mean(own < a), 0) - law$below)), 4.5 * .5 / sqrt(1e5))
    }
  }
