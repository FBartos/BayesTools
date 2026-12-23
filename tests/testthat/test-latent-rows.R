latent_rows <- function(family, y, trials = NULL, offset = NULL) {
  design <- bt_design(~ 1, data.frame(x = seq_along(y)))
  bt_latent_gaussian(design, y, family, trials, offset)
}

test_that("Polya-Gamma draws have the exact Laplace transform and moments", {
  set.seed(31)
  n <- 40000L
  for (shape in c(.04, .6, 1, 2.3, 3, 4, 5, 7.7, 30, 1000)) for (x in c(0, .7, -4, 9, 14, 25)) {
    w <- .Call(BayesTools:::C_bt_polya_gamma, n, shape, x)
    half <- abs(x) / 2
    mean <- shape * if (x == 0) .25 else tanh(half) / (4 * half)
    variance <- shape * if (x == 0) 1 / 24 else (sinh(abs(x)) - abs(x)) / (4 * abs(x)^3 * cosh(half)^2)
    rate <- 1 / mean
    log_cosh <- function(z) z + log1p(exp(-2 * z)) - log(2)
    transform <- exp(shape * (log_cosh(half) - log_cosh(sqrt((x^2 / 2 + rate) / 2))))
    values <- cbind(w, (w - mean)^2, exp(-rate * w))
    z <- (colMeans(values) - c(mean, variance, transform)) / (apply(values, 2, stats::sd) / sqrt(n))
    expect_lt(max(abs(z)), 4.5, label = sprintf("deviation for the shape %g at %g", shape, x))
  }
})

test_that("a small fraction of a Polya-Gamma shape keeps the law of the rest", {
  for (x in c(0, .01, 1)) {
    set.seed(35)
    whole <- .Call(BayesTools:::C_bt_polya_gamma, 2000L, 1, x)
    more <- .Call(BayesTools:::C_bt_polya_gamma, 20000L, 1 + 1e-6, x)
    expect_true(all(is.finite(more) & more > 0))
    expect_lt(abs(mean(more) - mean(whole)), 4.5 * stats::sd(whole) / sqrt(1800))
    # The fraction alone has the mean 1e-6 tanh(x/2) / (2x).
    small <- .Call(BayesTools:::C_bt_polya_gamma, 10L, 1e-6, x)
    expect_true(all(is.finite(small) & small >= 0))
  }
})

test_that("latent arrivals have the expected score of a Poisson count", {
  # A process with the count c and the log mean x has its last arrival at
  # exp(-A/c) and the next one a time B/exp(x) after one, for exponential A and
  # B. The normal mixtures replace the scores of both.
  v <- seq(-34, 4, .08)
  time <- exp(v)
  p <- .08 * exp(v - time)
  score <- function(law, e) {
    d <- outer(e, law[2L, ], "-")
    height <- rep(law[1L, ], each = length(e)) - .5 * rep(law[3L, ], each = length(e)) * d^2
    weight <- exp(height - do.call(pmax, as.data.frame(height)))
    rowSums(weight * d * rep(law[3L, ], each = length(e))) / rowSums(weight)
  }
  law <- function(count) {
    out <- .Call(BayesTools:::C_bt_log_gamma_mixture, count)
    out[, !is.na(out[1L, ])]
  }
  following <- law(0)
  # No component is too narrow for the sums over the values of v.
  for (count in c(0:19, 20, 1e5)) {
    expect_gt(min(1 / sqrt(law(count)[3L, ] * trigamma(max(count, 1)))), .1, label = paste("smallest SD for the count", count))
  }
  error <- function(count, x) {
    if (count == 0) return(sum(p * score(following, -log(1 + time / exp(x)) - x)) + exp(x))
    use <- which(p > 1e-10)
    last <- -expm1(-time[use] / count)
    rest <- -log(outer(last, time[use] / exp(x), "+")) - x
    sum(p[use] * score(law(count), time[use] / count - x)) + sum(outer(p[use], p[use]) * score(following, as.vector(rest))) - (count - exp(x))
  }
  # Rows with a rare event have to be accurate relative to their small mean.
  x <- log(c(1e-5, 1e-4, 5e-4, .001, .004, .02, .1, .3, .6, 1, 2, 3.5, 5.6, 7))
  expect_lt(max(abs(vapply(x, error, 0, count = 0)) / exp(x / 2)), 3e-4)
  for (count in c(1, 2, 5, 6, 19, 20, 45, 300, 1e5)) {
    limits <- log(count) + c(if (count < 6) -4 else -3.1, 2.5) / sqrt(count + 1)
    x <- seq(limits[1L], limits[2L], length.out = 6)
    expect_lt(max(abs(vapply(x, error, 0, count = count)) / exp(x / 2)), 3e-4, label = paste("error for the count", count))
  }
})

test_that("a mean that is not representable is an error", {
  rows <- latent_rows("poisson", 3)$rows
  for (x in c(36, 800)) expect_error(.Call(BayesTools:::C_bt_latent_draws, rows, x, 1, 1, 1L), "not representable")
})

test_that("latent variables reproduce the likelihood of every family", {
  set.seed(32)
  n <- 60000L
  check <- function(family, y, trials, x, sd = 1, shape = 1, log_density) {
    rows <- latent_rows(family, y, trials)$rows
    size <- length(y)
    value <- .Call(BayesTools:::C_bt_latent_values, rows, x, sd, shape)
    direct <- function(x) log_density(y, trials, x, sd, shape)
    h <- 1e-4
    if (family != "student") {
      expect_equal(value[, 2L], (direct(x + h) - direct(x - h)) / (2 * h), tolerance = 1e-5)
      expect_equal(value[, 3L], -(direct(x + h) - 2 * direct(x) + direct(x - h)) / h^2, tolerance = 1e-4)
    }
    draws <- .Call(BayesTools:::C_bt_latent_draws, rows, x, sd, shape, n)
    w <- draws[seq_len(size), , drop = FALSE]
    k <- draws[size + seq_len(size), , drop = FALSE]
    for (step in c(-.8, .6)) {
      to <- x + step * sd / sqrt(1 + rowMeans(w))
      expected <- direct(to) - direct(x)
      moved <- .Call(BayesTools:::C_bt_latent_values, rows, to, sd, shape)
      expect_equal(moved[, 1L] - value[, 1L], expected, tolerance = 1e-9)
      # The ratio of the likelihoods is the expected ratio of the Gaussian forms.
      ratio <- exp((k * (to - x) - w * (to^2 - x^2) / 2) / sd^2 - expected)
      z <- (rowMeans(ratio) - 1) / (apply(ratio, 1L, stats::sd) / sqrt(n) + 1e-12)
      expect_lt(max(abs(z)), 4.5, label = paste("deviation for", family))
    }
    value
  }
  binomial <- function(link) function(y, trials, x, sd, shape) stats::dbinom(y, trials, link(x), log = TRUE)
  y <- c(0, 1, 0, 3, 7, 150, 30)
  trials <- c(1, 1, 5, 4, 7, 400, 250)
  x <- c(-2, .3, -1.2, .4, 1.5, -.4, -1.1)
  check("logit", y, trials, x, log_density = binomial(stats::plogis))
  check("probit", y, trials, x, log_density = binomial(stats::pnorm))
  counts <- c(0, 0, 1, 2, 8, 31, 400)
  x <- c(-3, 1, .2, 1.1, 1.6, 3.6, 5.9)
  poisson <- function(y, trials, x, sd, shape) stats::dpois(y, exp(x), log = TRUE)
  check("poisson", counts, NULL, x, log_density = poisson)
  # Counts far from their mean
  check("poisson", c(0, 150, 40, 900, 100, 3), NULL, log(c(25, 6, 2, 400, 2500, 90)), log_density = poisson)
  negative <- function(y, trials, x, sd, shape) stats::dnbinom(y, size = shape, mu = exp(x), log = TRUE)
  student <- function(y, trials, x, sd, shape) stats::dt((y - x) / sd, shape, log = TRUE) - log(sd)
  # The shape enters the sum over all rows.
  for (law in list(list("negbinomial", negative, c(.3, 2.5, 40), counts, 1), list("student", student, c(1, 3.5, 30), x + c(-3, -1, 0, .2, 1, 2, 9), 1.7))) {
    total <- vapply(law[[3L]], function(shape) {
      value <- check(law[[1L]], law[[4L]], NULL, x, law[[5L]], shape, law[[2L]])
      value[1L, 4L] - sum(law[[2L]](law[[4L]], NULL, x, law[[5L]], shape))
    }, 0)
    expect_lt(diff(range(total)), 1e-9)
  }
  # Counts with a large shape are Poisson counts given a Gamma rate.
  check("negbinomial", c(0, 0, 2, 31, 400, 150), NULL, log(c(.1, 12, 1.5, 36, 380, 60)), shape = 1e4, log_density = negative)
  check("negbinomial", counts, NULL, c(-3, 1, .2, 1.1, 1.6, 3.6, 5.9), shape = 1e14, log_density = poisson)
})

test_that("one choice of latent variables serves a wide range of predictors", {
  # The point tests and the sampler keep the latent counts of a row for all
  # draws. The Gaussian forms must then reproduce the likelihood from both
  # ends of the range.
  set.seed(34)
  y <- c(3, 60, 500)
  design <- bt_design(~ 1, data.frame(x = 1:3))
  rows <- bt_latent_gaussian(design, y, "poisson")$rows
  n <- 40000L
  x <- log(c(.5, 40, 900))
  far <- log(c(20, 150, 300))
  draws <- .Call(BayesTools:::C_bt_latent_draws, rows, cbind(x, far), 1, 1, n)
  for (i in 1:2) {
    own <- cbind(x, far)[, i]
    w <- draws[1:3, seq(i, 2L * n, 2L)]
    k <- draws[4:6, seq(i, 2L * n, 2L)]
    to <- own + .7 / sqrt(1 + rowMeans(w))
    ratio <- exp(k * (to - own) - w * (to^2 - own^2) / 2 - stats::dpois(y, exp(to), log = TRUE) + stats::dpois(y, exp(own), log = TRUE))
    # Many latent counts add their errors, up to .01 for this step.
    expect_lt(max((abs(rowMeans(ratio) - 1) - .01) / apply(ratio, 1L, stats::sd)) * sqrt(n), 4.5)
  }
})

test_that("the likelihood is finite far from the data", {
  rows <- latent_rows("probit", c(0, 5, 2), c(5, 5, 5))$rows
  x <- c(40, -40, -60)
  value <- .Call(BayesTools:::C_bt_latent_values, rows, x, 1, 1)
  expect_equal(value[, 1L], c(5, 5, 2) * stats::pnorm(-abs(x), log.p = TRUE), tolerance = 1e-9)
  expect_equal(value[, 2L], c(-5, 5, 2) * exp(stats::dnorm(x, log = TRUE) - stats::pnorm(-abs(x), log.p = TRUE)), tolerance = 1e-8)
})

test_that("the weighted reduction equals the dense Gaussian density", {
  set.seed(32)
  n <- 50
  data <- data.frame(x = stats::rnorm(n), f = factor(sample(letters[1:3], n, TRUE)))
  design <- bt_design(~ x * f, data)
  a <- sample(rep(1:10, length.out = n))
  b <- sample(rep(1:7, length.out = n))
  Z <- cbind(1, data$x)
  y <- stats::rpois(n, 2)
  offset <- stats::rnorm(n)
  for (family in c("poisson", "student")) {
    for (terms in list(list(), list(a = list(Z = Z, group = a)),
                       list(a = list(Z = Z, group = a), b = list(Z = Z[, 1, drop = FALSE], group = b)))) {
      model <- bt_latent_gaussian(design, y, family, offset = offset, random = terms)
      w <- stats::rexp(n) * sample(c(1, 1, 5, 40), n, TRUE)
      k <- if (family == "student") w * y else stats::rnorm(n) * sqrt(w)
      sd <- if (family == "student") 1.6 else 1
      beta <- stats::rnorm(ncol(design$matrix))
      L <- lapply(terms, function(term) random_loading(ncol(term$Z)))
      value <- .Call(BayesTools:::C_bt_gaussian_values, .Call(BayesTools:::C_bt_latent_plan, model$rows, c(w, k)),
                     matrix(beta), sd, matrix(as.double(lower_values(L)), ncol = 1L), FALSE)
      V <- diag(1 / w)
      for (id in names(terms)) V <- V + tcrossprod(terms[[id]]$Z %*% L[[id]]) * outer(terms[[id]]$group, terms[[id]]$group, "==")
      R <- chol(V)
      z <- backsolve(R, k / w - offset - drop(design$matrix %*% beta), transpose = TRUE) / sd
      dense <- -.5 * sum(z^2) - sum(log(diag(R))) - .5 * sum(log(w))
      # Counts have E exp(k'eta - eta'w eta/2), without the constant k'k/w of
      # the working responses. A t law has the normalized density.
      dense <- dense + if (family == "student") -n * (log(sd) + .5 * log(2 * pi)) else sum(k^2 / w) / 2
      expect_lt(abs(drop(value) - dense), 1e-8)
    }
  }
})

test_that("the data of likelihoods with latent variables are checked", {
  bad <- "bt_invalid_model"
  expect_error(latent_rows("logit", c(1, .5), c(1, 1)), "whole number of successes", class = bad)
  expect_error(latent_rows("probit", c(1, 2), c(1, 1)), "successes", class = bad)
  expect_error(latent_rows("logit", c(1, 0), c(1, 0)), "trials", class = bad)
  expect_error(latent_rows("poisson", c(1, -1)), "count", class = bad)
  expect_error(latent_rows("negbinomial", c(1, 1.5)), "count", class = bad)
  expect_error(latent_rows("poisson", c(1, 1), c(2, 2)), "Only binomial data have trials", class = bad)
  expect_error(latent_rows("student", c(1, Inf)), "finite response", class = bad)
  expect_error(latent_rows("cauchit", c(1, 0)), "Use one 'family'", class = bad)
})
