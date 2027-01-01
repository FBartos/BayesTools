test_that("latent precisions follow the posterior of a noisy observation", {
  # y | e ~ N(e, 1), e | lambda ~ N(0, 1/lambda). Integrate out e
  # in observation space. Use the native mixing variable in each integral.
  y <- 1.6
  columns <- list(at = 0L, base = 1, mean = 0, raw = FALSE)
  set.seed(561)
  for (df in c(3, -1)) {
    precision <- function(x) if (df > 0) x else 1 / x
    joint <- function(x) {
      prior <- if (df > 0) stats::dgamma(x, df / 2, df / 2) else stats::dexp(x)
      prior * stats::dnorm(y, sd = sqrt(1 + 1 / precision(x)))
    }
    mass <- function(f) stats::integrate(f, 0, Inf, rel.tol = 1e-10)$value
    target <- mass(function(x) joint(x) / (1 + precision(x))) / mass(joint)
    scale <- list(columns = 0L, df = df, a = 0, b = 0)
    chain <- .Call(BayesTools:::C_bt_normal_chain, columns, list(0L), Inf,
                   list(scale), numeric(), matrix(1), y, 1, 12100L)
    # After the sweep and as drawn given the coefficient before it. The slices
    # of the sweep would hide an error of the draw.
    for (row in c(2L, 4L)) {
      lambda <- exp(-2 * chain[row, -(1:100)])
      # A bounded moment and six standard errors from 120 batches.
      batches <- colMeans(matrix(1 / (1 + lambda), 100L))
      expect_lt(abs(mean(batches) - target), 6 * stats::sd(batches) / sqrt(length(batches)))
    }
  }
})

test_that("axis SDs count a shared unit once and restore design order", {
  unit <- list(columns = c(2L, 3L), label = "pair", cells = c("b", "c"), weights = diag(2))
  plan <- bt_covariance(diag(3), matrix(1, 3, 3), "us", labels = letters[1:3], units = list(unit))
  # Supply separate SDs in place of the variance split.
  fields <- as.list.environment(plan)
  fields$axis_ids <- c("a", "pair")
  fields$laws$share1 <- NULL
  fields$laws$a <- fields$laws$pair <- prior("uniform", list(0, 5))
  draws <- cbind(a = c(4, 0), pair = c(2, 0), cpc3x1 = .8, cpc3x2 = .25)
  result <- bt_covariance_at(bt_record("bt_covariance", fields), draws)

  # Independent b and c. Given b, the residual SD of a is .8 and
  # its partial correlation with c is -.5. The common variance is 10.
  correlation <- rbind(c(1, .6, -.4), c(.6, 1, 0), c(-.4, 0, 1))
  covariance <- outer(c(4, 2, 2), c(4, 2, 2)) * correlation
  expect_equal(result$sd, rbind(c(4, 2, 2) / sqrt(10), c(0, 0, 0)))
  expect_equal(result$weights, rbind(covariance[plan$pairs] / 10, numeric(nrow(plan$pairs))))
})
