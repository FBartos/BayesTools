test_that("a reversed reporting scale preserves the active posterior mass", {
  # U on (0,1) has density 2u. X = lo + width U and T = 2 - 3 X.
  n <- 60L
  active <- rep(c(TRUE, TRUE, FALSE), n / 2)
  population <- list(chain = rep(1, length(active)), active = active)
  lo <- rep(c(-.4, .1), each = n / 2)
  width <- rep(c(1.7, .8), each = n / 2)
  u <- rep(sqrt((seq_len(n / 2) - .5) / (n / 2)), 2)
  x <- lo + width * u
  plan <- bt_ordinate_plan(x, lower = lo, upper = lo + width,
    log_kernel = function(i, z) log(z - lo[i]) + i / 5,
    inverse = function(i, t) list(value = (2 - t) / 3, log_jacobian = rep(-log(3), length(i))))
  at <- c(-1, .5)
  # Differentiate the conditional CDF, averaging over all rows including atoms.
  cdf <- function(t) sum(1 - pmin(1, pmax(0, ((2 - t) / 3 - lo) / width))^2) / length(active)
  target <- vapply(at, function(t) (cdf(t + 1e-5) - cdf(t - 1e-5)) / 2e-5, 0)
  cm <- bt_ordinate(plan, at, population = population)
  expect_equal(cm$values, target, tolerance = 1e-7)

  # Differentiate the proposal CDF in the original coordinate. Average
  # its density times the kernel ratio without any fitted mass correction.
  z <- stats::qlogis(u)
  proposal <- function(v) stats::pnorm(stats::qlogis((v - lo) / width), mean(z), stats::sd(z))
  w <- (proposal(x + 1e-6) - proposal(x - 1e-6)) / 2e-6
  reference <- vapply(at, function(t) {
    candidate <- ((2 - t) / 3 - lo) / width
    sum(w * ifelse(candidate > 0 & candidate < 1, candidate / u, 0)) / (3 * length(active))
  }, 0)
  iw <- bt_ordinate(plan, at, method = "IWMDE", population = population)
  expect_equal(iw$values, reference, tolerance = 1e-7)
})

test_that("Laplace precision draws follow the conditional variance mixture", {
  # Integrate over exponential variance, independently of the precision sampler.
  scale <- 1.6
  x <- 1.4
  joint <- function(v) stats::dexp(v, .5) * stats::dnorm(x, .2, scale * sqrt(v))
  below <- stats::integrate(joint, 0, 1, rel.tol = 1e-10)$value
  total <- stats::integrate(joint, 0, Inf, rel.tol = 1e-10)$value
  n <- 30000L
  set.seed(69)
  precision <- .mixture_precision(prior("laplace", list(.2, scale)), rep(x, n))
  # A Bernoulli mean has standard error at most 1/(2 sqrt(n)).
  expect_lt(abs(mean(precision > scale^-2) - below / total), 3 / sqrt(n))
})

test_that("direct integration over one slope gives its gate odds and contrast", {
  skip_if_not_installed("rjags")
  x <- rep(c(-1, 1), 3)
  y <- c(.1, .5, -.8, -.2, -.3, .7)
  design <- bt_design(~ x, data.frame(x), scale = FALSE)
  likelihood <- bt_gaussian(design, y)
  point <- function(a) prior("point", list(a))
  laws <- list(intercept = point(.2), x = prior("normal", list(.1, .6), list(0, Inf)),
               sigma = point(.8))
  model <- bt_regression(design, character(), list(), laws, list(x = point(0)),
                         gaussian = list(likelihood = likelihood))
  fit <- bt_fit(model, chains = 1, cores = 1, sample = 60, burnin = 60, adapt = 60,
                seed = 25, silent = TRUE)
  # The nuisance parameters are fixed. Every draw must give the same answer.
  likelihood_at <- function(b) prod(stats::dnorm(y, .2 + x * b, .8))
  joint <- function(b) vapply(b, likelihood_at, 0) * stats::dnorm(b, .1, .6) / stats::pnorm(.1 / .6)
  open <- stats::integrate(joint, 0, Inf, rel.tol = 1e-11)$value
  closed <- likelihood_at(0)
  odds <- bt_gaussian_inclusion(fit, likelihood)
  expect_equal(odds$log_odds, log(open / closed), tolerance = 1e-7)
  w <- stats::setNames(-2, design$ids[2])
  result <- bt_gaussian_ordinate(fit, likelihood, w, -.6, conditional = FALSE)
  expect_equal(result$values, joint(.3) / (2 * (open + closed)), tolerance = 1e-7)
})
