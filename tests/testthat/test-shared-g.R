shared_data <- function(n = 25) {
  set.seed(5)
  d <- data.frame(a = stats::rnorm(n))
  d$b <- 3 * (.7 * d$a + .7 * stats::rnorm(n))
  d$ab <- d$a * d$b
  d$f <- factor(rep_len(c("u", "v", "w"), n))
  d$y <- .5 * d$a + .1 * d$b + stats::rnorm(n)
  d
}

test_that("a shared g prior is declared for single continuous columns", {
  d <- shared_data()
  bad <- "BayesTools_structured_law_error"
  expect_match(bt_law_info(prior_g())$label, "shared g InvGamma")
  expect_error(prior_g(0), class = bad)
  expect_error(prior_g(prior("normal", list(0, 1))), class = bad)
  expect_error(prior_g(prior("point", list(1))), class = bad)
  expect_error(prior_g(terms = "intercept"), class = bad)
  draw <- function(formula, data = d, nulls = list(), law = prior_g()) {
    bt_structured_rng(bt_design(formula, data), list(slopes = law), 10L, nulls)
  }
  expect_error(draw(~ a + f), "continuous predictors", class = bad)
  expect_error(draw(~ a + b, transform(d, b = 2 * a)), "linearly independent", class = bad)
  expect_error(draw(~ a + b, nulls = list(a = prior("normal", list(0, 1)))), "zero point null", class = bad)
})

test_that("every configuration has the prior of its own model", {
  d <- shared_data()
  design <- bt_design(~ a + b + ab, d, scale = FALSE)
  zero <- prior("point", list(0))
  set.seed(2)
  source <- bt_structured_rng(design, list(slopes = prior_g(.5)), 60000L, list(a = zero, b = zero))
  x <- as.matrix(source)
  expect_equal(unique(x[, "regularization_scale[1]"]), sqrt(.5))
  X <- scale(as.matrix(d[c("a", "b", "ab")]), scale = FALSE)
  open <- x[, c("mu_a", "mu_b")] != 0
  for (case in list(c(TRUE, TRUE), c(FALSE, TRUE), c(FALSE, FALSE))) {
    S <- c(which(case), 3L)
    z <- x[open[, 1] == case[1] & open[, 2] == case[2], S, drop = FALSE]
    expected <- .5 * solve(crossprod(X[, S, drop = FALSE]) / nrow(d))
    size <- sqrt(diag(expected))
    expect_lt(max(abs(stats::cov(z) - expected) / outer(size, size)), .05)
  }
  # Units of a predictor do not matter.
  fitted <- function(data) bt_structured_rng(bt_design(~ a + b, data, scale = FALSE), list(slopes = prior_g()), 5L)
  set.seed(3)
  one <- as.matrix(fitted(d))
  set.seed(3)
  two <- as.matrix(fitted(transform(d, b = 1000 * b)))
  expect_equal(one[, "mu_b"], 1000 * two[, "mu_b"])
})

test_that("a polynomial has one gate and the prior of its columns", {
  d <- shared_data()
  design <- bt_design(~ a + poly(b, 2), d, scale = FALSE)
  zero <- prior("point", list(0))
  set.seed(2)
  x <- as.matrix(bt_structured_rng(design, list(slopes = prior_g(.5)), 60000L, list("poly(b, 2)" = zero)))
  open <- x[, design$ids[-1L]] != 0
  expect_identical(open[, 2], open[, 3])
  expect_lt(abs(mean(open[, 2]) - .5), .01)
  X <- scale(design$matrix[, -1L], scale = FALSE)
  expected <- .5 * solve(crossprod(X) / nrow(d))
  size <- sqrt(diag(expected))
  expect_lt(max(abs(stats::cov(x[open[, 2], design$ids[-1L]]) - expected) / outer(size, size)), .05)
})

test_that("gated models with a shared g reproduce enumeration", {
  skip_if_not_installed("rjags")
  d <- shared_data()
  design <- bt_design(~ a + b + ab, d, scale = FALSE)
  law <- prior_g(prior("betaprime", list(1, .5, 1/25)), terms = c("a", "b", "ab"), sigma = 1)   # hyper-g with a = 3
  # Terms with one g can have different inclusion probabilities.
  laws <- lapply(c(1, 3, 1), function(w) { law$weight <- w; law })
  odds <- log(c(1, 3, 1) / c(1, 2, .5))
  X <- design$matrix
  P <- crossprod(X)
  g <- drop(crossprod(X, d$y))
  G <- crossprod(scale(X[, -1], scale = FALSE)) / 25
  grid <- seq(-9, 14, length.out = 151)
  prior <- log(.5 * 25) - 1.5 * log1p(25 * exp(grid)) + grid + log(grid[2] - grid[1])
  states <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  cells <- do.call(rbind, lapply(1:8, function(i) {
    S <- which(states[i, ] == 1)
    use <- c(1, 1 + S)
    t(vapply(if (length(S)) seq_along(grid) else 1L, function(u) {
      V <- diag(9, length(use))
      if (length(S)) V[-1, -1] <- exp(grid[u]) * solve(G[S, S])
      A <- P[use, use] + solve(V)
      mean <- drop(solve(A, g[use]))
      c(.5 * sum(mean * g[use]) - .5 * as.numeric(determinant(A)$modulus + determinant(V)$modulus) +
          if (length(S)) prior[u] else 0, states[i, ], replace(numeric(4), use, mean))
    }, numeric(8)))
  }))
  model <- function(gated) {
    priors <- c(list(prior("normal", list(0, 3))), laws)
    nulls <- lapply(c(1, 2, .5), function(w) prior("point", list(0), prior_weights = w))
    bt_regression(design, character(), list(), stats::setNames(priors, design$ids),
                  if (gated) stats::setNames(nulls, design$ids[-1]) else list(),
                  gaussian = list(likelihood = bt_gaussian(design, d$y), sd = "1"))
  }
  run <- function(model, ...) bt_fit(model, chains = 2, sample = 10000, burnin = 500, adapt = 500, seed = 4, silent = TRUE,
                                     samplers = list(gates = TRUE, blocks = TRUE, gaussian = bt_gaussian_sampler(model)))
  gated <- model(TRUE)
  fit <- run(gated)
  expect_true("BayesTools::GaussianReduced" %in% names(fit$execution$samplers))
  weight <- cells[, 1] + cells[, 2:4] %*% odds
  weight <- drop(exp(weight - max(weight)))
  exact <- colSums(weight * cells[, -1]) / sum(weight)
  x <- cbind(fit$events[, c("a", "b", "ab")], as.matrix(fit$population)[, design$ids])
  batch <- rowsum(unname(x), rep(1:200, each = 100)) / 100
  expect_lt(max(abs(colMeans(x) - exact) / sqrt(apply(batch, 2, stats::var) / 200)), 4)

  # Evidence of the model with all terms
  fit <- run(model(FALSE))
  rows <- rowSums(cells[, 2:4]) == 3
  constant <- -25 / 2 * log(2 * pi) - sum(d$y^2) / 2
  expect_lt(abs(bt_bridge(fit)$logml - constant - log(sum(exp(cells[rows, 1])))), .02)

  # The scale of g is relative to one information per observation.
  expect_error(bt_regression(design, character(), list(), stats::setNames(c(list(prior("normal", list(0, 3))), laws), design$ids),
                             gaussian = list(likelihood = bt_gaussian(design, d$y, weights = 1:25), sd = "1")),
               "equal observation weights", class = "BayesTools_structured_law_error")
  binomial <- function(trials) bt_regression(design, character(), list(),
    stats::setNames(c(list(prior("normal", list(0, 3))), laws), design$ids),
    gaussian = list(likelihood = bt_latent_gaussian(design, rep(0:1, length.out = 25), "logit", trials), replay_data = list(y = rep(0:1, length.out = 25), trials = trials),
      replay = sprintf("for (i in 1:N) { y[i] ~ dbin(ilogit(%s), trials[i]) }", paste0(design$ids, " * X[i,", seq_along(design$ids), "]", collapse = " + "))))
  expect_error(binomial(rep(1:5, 5)), "numbers of trials", class = "BayesTools_structured_law_error")
  expect_s3_class(binomial(rep(2, 25)), "bt_model")
})

test_that("the marginal prior of a coefficient follows from its share of the Gram matrix", {
  d <- shared_data()
  design <- bt_design(~ a + b, d, scale = FALSE)
  shared <- function(...) prior_g(..., sigma = 1)
  laws <- function(g) list(intercept = prior("normal", list(0, 1)), slopes = g)
  X <- scale(as.matrix(d[c("a", "b")]), scale = FALSE)
  size <- sqrt(solve(crossprod(X) / 25)[2, 2])
  at <- c(-.2, .05, .4)
  probability <- function(g, nulls = list(), w = c(mu_b = 1)) {
    model <- bt_regression(design, character(), list(), laws(g), nulls, gaussian = list(likelihood = bt_gaussian(design, d$y), sd = "1"))
    vapply(at, function(x) bt_linear_probability(model, w, x, conditional = FALSE)$below, numeric(1))
  }
  # Zellner-Siow is a multivariate Cauchy, and a fixed g is normal.
  expect_equal(probability(shared()), stats::pcauchy(at, 0, sqrt(1/8) * size), tolerance = 1e-8)
  expect_equal(probability(shared(.5)), stats::pnorm(at, 0, sqrt(.5) * size), tolerance = 1e-8)
  expect_equal(probability(shared(), list(b = prior("point", list(0)))),
               .5 * stats::pcauchy(at, 0, sqrt(1/8) * size) + .5 * (at >= 0), tolerance = 1e-8)
  # These priors are mixtures over the inclusion of the other term, sums over
  # correlated coefficients, or have no closed form.
  bad <- "BayesTools_linear_target_unavailable"
  expect_error(probability(shared(), list(a = prior("point", list(0)))), class = bad)
  expect_error(probability(shared(), w = c(mu_a = 1, mu_b = 1)), class = bad)
  expect_error(probability(shared(prior("lognormal", list(0, 1)))), class = bad)
})

test_that("the coefficients of a shared g prior are in units of the residual SD", {
  expect_identical(attr(prior_g(), "multiply_by"), "sigma")
  expect_identical(attr(prior_g(sigma = 1), "multiply_by"), 1)
  bad <- "BayesTools_structured_law_error"
  for (sigma in list(0, NA_real_, c("a", "b"), "", NULL)) expect_error(prior_g(sigma = sigma), "sigma", class = bad)
  d <- shared_data()
  design <- bt_design(~ a + b, d, scale = FALSE)
  model <- function(...) {
    bt_regression(design, character(), list(), list(intercept = prior("normal", list(0, 1)), slopes = prior_g(...),
                                                    sigma = prior("lognormal", list(0, 1))),
                  gaussian = list(likelihood = bt_gaussian(design, d$y), sd = "sigma"))$modifiers
  }
  expect_identical(model(), list(mu_a = "sigma", mu_b = "sigma"))
  expect_length(model(sigma = 1), 0L)
  # A model without a residual SD needs a number.
  expect_error(bt_regression(design, character(), list(), list(intercept = prior("normal", list(0, 1)), slopes = prior_g()),
                             gaussian = list(likelihood = bt_gaussian(design, d$y), sd = "1")), "multiplier")
})
