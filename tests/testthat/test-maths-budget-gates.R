test_that("a vector gate has the integrated odds and coefficients under both budget actions", {
  # Independent unit-rate Gammas of shapes 1, 2, 2 make the numerator of W.
  # The first two share one unit with a Beta(1, 2) split. Both random parts
  # are closed. Opening the fixed gate uses the first Gamma under removal
  # and all three under redistribution, over a common Gamma(3) denominator.
  map <- matrix(c(1, .3, -.2, .7), 2)
  units <- list(
    list(alpha = 3, fixed = TRUE, random = TRUE, c = 1, d = 2,
         open = FALSE, columns = 1:2, map = map),
    list(alpha = 2, fixed = FALSE, random = TRUE, c = 1, d = 1,
         open = FALSE, columns = integer(), map = matrix(0, 0, 0))
  )
  y <- c(.9, -.6)
  precision <- c(5, 3)
  inclusion <- .4

  # Average the Gaussian likelihood ratio over the circle. Integrate over
  # f/(1+f), which is Beta by the Gamma representation above.
  angle <- 2 * pi * (0:127) / 128
  rays <- map %*% rbind(cos(angle), sin(angle))
  exact <- function(shape) {
    integrand <- function(p) {
      beta <- rays * sqrt(p / (1 - p))
      ratio <- exp(colSums(precision * (y^2 - (y - beta)^2)) / 2)
      c(mean(ratio), drop(beta %*% ratio) / length(ratio)) * stats::dbeta(p, shape, 3)
    }
    open <- vapply(1:3, function(j) {
      stats::integrate(function(p) vapply(p, function(x) integrand(x)[j], 0),
                       0, 1, rel.tol = 1e-9)$value
    }, 0)
    inclusion * open / (1 - inclusion + inclusion * open[1])
  }

  set.seed(319)
  for (redistribute in c(FALSE, TRUE)) {
    chain <- .Call(BayesTools:::C_bt_budget_chain, units, c(5, 3, redistribute),
                   diag(precision), precision * y, c(stats::qlogis(inclusion), 0), 20500L)
    values <- t(chain[c(1, 7, 8), 501:20500])
    batches <- rowsum(values, rep(1:40, each = 500)) / 500
    se <- apply(batches, 2, stats::sd) / sqrt(40)
    expected <- exact(if (redistribute) 5 else 1)
    expect_lt(max(abs(colMeans(values) - expected) / se), 5,
              label = if (redistribute) "redistributed shares" else "kept shares")
  }
})
