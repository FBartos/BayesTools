test_that("a dense proposal and beta change of variables give the warped scores", {
  train <- cbind(u = c(-1, .2, .4, 1, 1.6, 2), x = c(1, 3, 5, 2, 6, 4))
  z <- cbind(u = c(-.7, .8, 1.2), x = c(.2, 1, 1.5))
  space <- .bridge_space(train, c(-Inf, 0), c(Inf, Inf))
  w <- .bridge_whiten(z, space)
  target <- list(ids = colnames(z), logits = list(u = prior("beta", list(2, 3))),
                 blocks = list(list(ids = "x", context = .law_context(prior("gamma", list(2, 1))))),
                 callback = function(v) stats::dnorm(.5, v[1] + v[2], 2, log = TRUE))

  # Evaluate the density in (log odds, log x) units, without whitening.
  joint <- function(row) {
    u <- stats::plogis(row[1])
    x <- exp(row[2])
    stats::dbeta(u, 2, 3) * stats::dgamma(x, 2, 1) * stats::dnorm(.5, u + x, 2) *
      u * (1 - u) * x
  }
  training <- cbind(train[, 1], log(train[, 2]))
  center <- colMeans(training)
  sigma <- stats::cov(training)
  expected <- apply(z, 1, function(row) {
    d <- row - center
    proposal <- exp(-sum(d * solve(sigma, d)) / 2) / (2 * pi * sqrt(det(sigma)))
    log((joint(row) + joint(2 * center - row)) / (2 * proposal))
  })
  expect_equal(.bridge_scores(w, z, NULL, target, space, TRUE, NULL), expected, tolerance = 1e-12)
})

test_that("enumerated posterior and proposal masses determine evidence and its error", {
  f <- c(2, 5, 1, 0)
  q <- c(1, 0, 2, 1) / 4
  Z <- sum(f)
  # Three exact copies of the posterior frequencies. State two is uncovered.
  post <- rep(c(2, 1, 2, 3, 2, 1, 2, 2), 3)
  prop <- rep(1:4, 16 * q)
  n <- length(post)
  m <- length(prop)
  score <- log(f / q)
  result <- .bridge_solve(score[post], score[prop], rep(1:8, each = 3), "normal",
                          100L, post_covered = q[post] > 0)
  expect_equal(result$logml, log(Z), tolerance = 1e-10)
  expect_equal(result$coverage_rate, 3 / 8)

  # Differentiate the original ratio of bridge integrals numerically.
  h <- function(t) 1 / (n * f + m * t * q)
  equation <- function(b) {
    weight <- h(exp(b))
    log(mean((f * weight)[prop]) / mean((q * weight)[post])) - b
  }
  step <- 1e-5
  slope <- (equation(log(Z) - step) - equation(log(Z) + step)) / (2 * step)
  a <- (q * h(Z))[post]
  b <- (f * h(Z))[prop]
  # For chains of length three there is no autocorrelation correction.
  groups <- matrix(a, 3)
  within <- mean(apply(groups, 2, stats::var)) / n
  between <- stats::var(colMeans(groups)) / ncol(groups)
  va <- max(within, between)
  error <- sqrt(va / mean(a)^2 + stats::var(b) / (m * mean(b)^2)) / slope
  expect_equal(result$mcse_logml, error, tolerance = 1e-8)
  expect_equal(result$posterior_ess, min(n, stats::var(a) / va))
  cross <- n * m * Z * f * q * h(Z)^2
  expect_equal(result$overlap, 4 * mean(c(cross[post], cross[prop])), tolerance = 1e-10)
  record <- structure(result, class = "bt_bridge_result")
  expect_equal(bt_bridge_error_measures(record)$re2, error^2, tolerance = 1e-8)
})

test_that("the long-run variance counts adjacent pairs on the original timeline", {
  # For four -1 then four +1, the unscaled lag products are
  # 8, 5, 2, -1, -4, -3, -2, -1. Only the first two pairs survive.
  x <- rep(c(-1, 1), each = 4)
  long <- (8 / 7) * (2 * (13 + 1) / 8 - 1)
  expect_equal(bt_mean_mcse(x)^2, long / 8)
  expect_equal(bt_mean_mcse(c(rbind(x, -x)), rep(1:2, 8))^2, long / 16)
})

test_that("conditioning twice agrees with summing original joint row masses", {
  first <- bt_draws(cbind(x = c(0, 1, 2)), log_weights = log(c(6, 1, 3)))
  second <- bt_draws(cbind(x = c(0, 4, 9)), log_weights = log(c(7, 2, 1)))
  mix <- bt_ensemble(list(first, second), log(c(1, 1)))
  retained <- bt_samples(mix, event = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE))
  draws <- bt_samples(retained, event = c(TRUE, FALSE, TRUE, TRUE, TRUE))
  x <- c(0, 2, 4, 9)
  mass <- c(6, 3, 2, 1) / 20
  info <- bt_sample_info(draws)
  expect_equal(exp(attr(info, "log_event_mass")), sum(mass))
  expect_equal(exp(attr(info, "log_model_mass")), c(.75, .25))
  expect_equal(exp(info$log_weight), mass / sum(mass))
  probs <- c(0, .5, .75, .76, 1)
  summary <- bt_summary(draws, probs)
  # Replicate each row according to its exact integer mass.
  population <- rep(x, c(6, 3, 2, 1))
  expect_equal(summary$mean, mean(population))
  expect_equal(summary$sd, sqrt(mean(population^2) - mean(population)^2))
  expect_equal(as.numeric(summary[1, 4:8]), c(0, 0, 2, 4, 9))
  expect_equal(as.numeric(bt_quantiles(x, .5)), 3)
})

test_that("paired evidence and separate log medians give distinct comparisons", {
  a <- structure(list(logml = log(c(1, 2, 20))), class = "bt_bridge_result")
  b <- structure(list(logml = log(c(4, 1, 5))), class = "bt_bridge_result")
  comparison <- bf(a, b)
  expect_equal(comparison$bf, c(.25, 2, 4))
  expect_equal(comparison$bf_median_based, .5)
  expect_equal(as.data.frame(comparison)$value[5:7], c(.25, 4, 1.875))
  mass <- cbind(c(3, 6, 60), c(4, 1, 5))
  expect_equal(unname(post_prob(a, b, prior_prob = c(3, 1))), mass / rowSums(mass))
  expect_equal(bt_model_weights(log(c(1, 4)), c(3, 1), rep("exact", 2)), c(3, 4) / 7)
})
