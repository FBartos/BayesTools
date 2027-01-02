# Statements about a normal mean x and an independent z with known posteriors
hypothesis_source <- function(n = 20000L, prior_atom = 0) {
  set.seed(1)
  posterior <- cbind(x = stats::rnorm(n, .4, .5), z = stats::rnorm(n, -.1, .3))
  zero <- rep(prior_atom > 0, n) & stats::runif(n) < .2
  posterior[zero, "x"] <- 0
  side <- function(text) bt_affine(text, function(label) list(weights = stats::setNames(1, label), offset = 0))
  contrast <- function(left, right = NULL) {
    out <- side(if (is.null(right)) left else paste0("(", left, ") - (", right, ")"))
    c(out, list(label = left))
  }
  prior <- function(target, bounds, contrasts = NULL) {
    sd <- sqrt(sum(target$weights^2))
    atom <- if (setequal(names(target$weights), "x")) prior_atom else 0
    cells <- if (length(bounds)) {
      bt_partition_cells((1 - atom) * stats::pnorm(bounds / sd) + atom * (bounds > 0),
                         (1 - atom) * stats::pnorm(-bounds / sd) + atom * (bounds < 0), atom * (bounds == 0))
    } else 1
    if (is.null(contrasts)) cells else list(continuous = cells, atoms = list())
  }
  project <- function(target) drop(posterior[, names(target$weights), drop = FALSE] %*% target$weights)
  draws <- function(target, bounds) {
    list(values = project(target), atom = zero, event = rep(TRUE, n), groups = names(target$weights))
  }
  point <- function(target, at, label) {
    values <- project(target)
    shared <- list(event = rep(TRUE, n), groups = names(target$weights))
    if (prior_atom > 0 && at == 0) return(c(shared, list(indicator = zero, p = prior_atom)))
    height <- c(stats::dnorm(at, 0, sqrt(sum(target$weights^2))), stats::dnorm(at, mean(values), stats::sd(values)))
    c(shared, list(log_bf = log(height[1L] / height[2L]), prior_density = height[1L], posterior_density = height[2L], method = "normal"))
  }
  bt_hypothesis_source(contrast, prior, draws, point, rep(1:2, each = n / 2))
}

test_that("regions, intervals and logical regions compare posterior with prior odds", {
  source <- hypothesis_source()
  bf <- function(statement) exp(bt_hypothesis(statement, source)$tests[[1L]]$log_bf)
  odds <- function(q, p) q / (1 - q) / (p / (1 - p))
  post <- function(at) stats::pnorm(at, .4, .5)
  expect_equal(bf("x > 0"), odds(1 - post(0), .5), tolerance = .03)
  expect_equal(bf("x > 0") * bf("x <= 0"), 1)
  expect_equal(bf("2 * x > 1"), odds(1 - post(.5), 1 - stats::pnorm(.5)), tolerance = .03)
  inside <- odds(post(.5) - post(-.5), diff(stats::pnorm(c(-.5, .5))))
  expect_equal(bf("-.5 < x < .5"), inside, tolerance = .03)
  expect_equal(bf("x > -.5 & x < .5"), bf("-.5 < x < .5"))
  expect_equal(bf("!(x < -.5 | x > .5)"), bf("-.5 <= x <= .5"))
  expect_equal(bf("x > z"), odds(stats::pnorm(.5 / sqrt(.34)), .5), tolerance = .03)
  expect_equal(bf("x > 0 vs x < 0"), (1 - post(0)) / post(0), tolerance = .03)
})

test_that("points are null hypotheses and several hypotheses compare with their mixture", {
  source <- hypothesis_source()
  test <- bt_hypothesis("x = 0", source)$tests[[1L]]
  expect_identical(c(test$alternative, test$null), c("x != 0", "x = 0"))
  expect_equal(exp(test$log_bf), stats::dnorm(0) / stats::dnorm(0, .4, .5), tolerance = .03)
  expect_identical(bt_hypothesis("x != 0 vs x = 0", source)$tests[[1L]]$log_bf, test$log_bf)
  three <- bt_hypothesis("x < 0 vs x = 0 vs x > 0", source, pairwise = TRUE)
  score <- -vapply(c("x < 0", "x = 0", "x > 0"), function(s) bt_hypothesis(paste("unconstrained vs", s), source)$tests[[1L]]$log_bf, 0)
  bf <- exp(vapply(three$tests, `[[`, 0, "log_bf"))
  expect_equal(bf, vapply(1:3, function(j) exp(score[[j]]) / mean(exp(score[-j])), 0))
  expect_length(three$pairs, 3L)
  table <- bt_hypothesis_table(three$tests, three$pairs, BF01 = TRUE)
  expect_output(print(table, digits = 2, na.pr = "."), "BF01")
  expect_error(print(table, logBF = TRUE), "Unsupported print argument", class = "bt_error")
  expect_error(print(table, scientific = 0), "TRUE or FALSE", class = "BayesTools_table_input")
  expect_equal(table$BF, 1 / bf)
  expect_identical(table$pairwise$Null, c("x = 0", "x > 0", "x > 0"))
  expect_named(as.data.frame(table$hypothesis)[c("Alternative", "Null", "BF01")])
})

test_that("a value of whole models is compared by its probability", {
  source <- hypothesis_source(prior_atom = .5)
  test <- bt_hypothesis("x = 0", source)$tests[[1L]]
  expect_equal(exp(test$log_bf), .8 / .2, tolerance = .03)
  expect_true(test$error > 0 && test$error < 5)
  expect_equal(bt_hypothesis("x >= 0", source)$tests[[1L]]$prior_prob_alt, .75)
  # The order of the hypotheses and the sign of equality do not matter.
  log_bf <- function(statement) bt_hypothesis(statement, source)$tests[[1L]]$log_bf
  expect_equal(log_bf("x != 0 vs x = 0"), test$log_bf)
  expect_equal(log_bf("x = 0 vs x != 0"), -test$log_bf)
  expect_equal(log_bf("x != 0 vs x == 0"), test$log_bf)
  expect_equal(log_bf("x > 0 vs x != 0"), log_bf("x > 0 vs x = 0") - test$log_bf)
})

test_that("a point and its negation need support only where they are compared", {
  source <- function(hit) {
    base <- hypothesis_source(prior_atom = .5)
    base$point <- function(target, at, label) list(indicator = rep(hit, 20000L), p = .5, event = rep(TRUE, 20000L), groups = "x")
    base
  }
  for (statement in c("x = 0", "x != 0", "x != 0 vs x = 0", "x = 0 vs x != 0")) for (hit in c(TRUE, FALSE)) {
    test <- bt_hypothesis(statement, source(hit))$tests[[1L]]
    expect_identical(test$log_bf, if (hit == (statement == "x = 0 vs x != 0")) Inf else -Inf)
    expect_match(test$warning, "No posterior draw supports one")
  }
  expect_equal(bt_hypothesis("x != 0 vs unconstrained", source(FALSE))$tests[[1L]]$log_bf, log(2))
  incomplete <- source(FALSE)
  incomplete$point <- function(target, at, label) list(indicator = rep(FALSE, 20000L), event = rep(TRUE, 20000L), groups = "x")
  expect_error(bt_hypothesis("x != 0", incomplete), "prior probability", class = "BayesTools_hypothesis_unavailable")
  # Both sides use one evaluation, with one warning.
  calls <- 0
  once  <- source(TRUE)
  once$point <- function(target, at, label) {
    calls <<- calls + 1
    warning("imprecise")
    list(log_bf = 0, event = rep(TRUE, 20000L), groups = "x", method = "normal")
  }
  expect_length(capture_warnings(bt_hypothesis("x != 0 vs x == 0", once)), 1L)
  expect_length(capture_warnings(bt_hypothesis("x = 0", once)), 1L)
  expect_identical(calls, 1)
  expect_identical(bt_hypothesis("x != 0 vs x = 0", source(FALSE))$tests[[1L]]$log_bf, Inf)
})

test_that("the statement does not depend on the order of the parameters", {
  source <- hypothesis_source()
  log_bf <- function(statement) bt_hypothesis(statement, source)$tests[[1L]]$log_bf
  expect_equal(log_bf("x > z vs z > x"), log_bf("x > z"))
  expect_equal(log_bf("x > z & z < x"), log_bf("x > z"))
  expect_equal(log_bf(".1 * x + .3 * z > 0 vs x + 3 * z < 0"), log_bf("x + 3 * z > 0"))
  # A parameter that cancels, also in the declared direction
  contrast <- source$contrast
  source <- bt_hypothesis_source(function(...) {
    out <- contrast(...)
    c(out, list(declared_base = out$weights, declared_scale = 1))
  }, source$prior, source$draws, source$point, source$chain)
  expect_equal(log_bf("x + z > x & x + z < x + .3"), log_bf("z > 0 & z < .3"))
})

test_that("one hypothesis with all draws excludes the others", {
  tests <- bt_hypothesis("x < -20 vs -20 <= x <= 20 vs x > 20", hypothesis_source())$tests
  expect_identical(vapply(tests, `[[`, 0, "log_bf"), c(-Inf, Inf, -Inf))
  # A hypothesis without draws adds no error to the others.
  source <- hypothesis_source()
  tests <- bt_hypothesis("x < -20 vs -20 <= x <= .4 vs x > .4", source)$tests
  expect_equal(tests[[3L]]$error, bt_hypothesis("x > .4 vs -20 <= x <= .4", source)$tests[[1L]]$error)
})

test_that("a region of several contrasts uses joint prior draws", {
  source <- hypothesis_source()
  fails <- function(source, message) expect_error(bt_hypothesis("x > 0 & z > x", source), message, class = "BayesTools_hypothesis_statement")
  fails(source, "coefficients of one term")
  one_term <- source$draws
  source$draws <- function(...) replace(one_term(...), "groups", "f")
  fails(source, "joint prior")
  n <- 1e5
  set.seed(2)
  prior <- cbind(x = stats::rnorm(n), z = stats::rnorm(n))
  source$joint <- function(contrasts, groups) sapply(contrasts, function(target) drop(prior[, names(target$weights), drop = FALSE] %*% target$weights))
  test <- function(statement) bt_hypothesis(statement, source)$tests[[1L]]
  # P(0 < x < z) = 1 / 8 for independent standard normal parameters
  posterior <- stats::integrate(function(x) stats::dnorm(x, .4, .5) * stats::pnorm(x, -.1, .3, lower.tail = FALSE), 0, Inf)$value
  region <- test("(x > 0) & (z > x)")
  expect_equal(c(region$prior_prob_alt, region$posterior_prob_alt), c(1 / 8, posterior), tolerance = .05)
  expect_identical(region$parameter, "f")
  expect_equal(test("!(x > 0 & z > x)")$log_bf, -region$log_bf)
  expect_equal(test("x > 0 & z > x vs unconstrained")$log_bf, log(region$posterior_prob_alt / region$prior_prob_alt))
  # Every order of three quantities has the same prior probability.
  expect_equal(test("x > 0 & z > x vs z > 0 & x > z")$prior_prob_null, 1 / 8, tolerance = .05)
})

test_that("simulated prior probabilities add their error", {
  source <- hypothesis_source()
  exact <- bt_hypothesis("x > 0", source)$tests[[1L]]$error
  prior <- source$prior
  source <- bt_hypothesis_source(source$contrast, function(...) structure(prior(...), draws = 100), source$draws, source$point, source$chain)
  # The variance of a log odds with probability .5 from 100 draws is 1 / 25.
  expect_equal(bt_hypothesis("x > 0", source)$tests[[1L]]$error, sqrt(exact^2 + 100^2 / 25))
  # So does a stated error of a probability by integration.
  source <- bt_hypothesis_source(source$contrast, function(...) structure(prior(...), error = .01), source$draws, source$point, source$chain)
  expect_equal(bt_hypothesis("x > 0", source)$tests[[1L]]$error, sqrt(exact^2 + (100 * .01 / .25)^2))
})

test_that("unclear, overlapping and unsupported statements fail", {
  source <- hypothesis_source()
  fails <- function(statement, message) {
    expect_error(bt_hypothesis(statement, source), message, class = "BayesTools_hypothesis_statement")
  }
  fails("x", "point, direction or interval")
  fails("1 > x > 0", "increasing interval")
  fails("x < .5 vs x = 0 vs x > 0", "overlap")
  fails("x > 0 vs z < 0", "same target")
  fails("x > 0 vs z != 0", "same target")
  fails("x > 0 vs x > 0", "are the same")
  fails("x = 0 vs x == 0", "are the same")
  missing <- bt_hypothesis_source(source$contrast, source$prior, function(...) {
    out <- source$draws(...)
    out$values[1L] <- NA
    out
  }, source$point, source$chain)
  expect_error(bt_hypothesis("x > 0", missing), "without missing values", class = "BayesTools_hypothesis_unavailable")
  # The point and the region condition on different draws.
  event <- function(...) replace(source$point(...), "event", list(rep(c(TRUE, FALSE), 10000)))
  other <- bt_hypothesis_source(source$contrast, source$prior, source$draws, event, source$chain)
  for (statement in c("x = 0 vs x > 0", "x != 0 vs x > 0", "x > 0 vs x != 0")) {
    expect_error(bt_hypothesis(statement, other), "inclusion event", class = "BayesTools_hypothesis_unavailable")
  }
  fails("x > 100", "positive prior probability")
  fails("x > 0 & x = 1", "inequalities or intervals")
  expect_error(bt_hypothesis("x - x > 0", source), "nonconstant", class = "BayesTools_linear_target_unavailable")
  # Without draws on either side the Bayes factor is undefined.
  expect_identical(bt_hypothesis("x > 5", source)$tests[[1L]]$log_bf, -Inf)
  empty <- bt_hypothesis("x > 5 vs x < -5", source)$tests[[1L]]
  expect_identical(empty$log_bf, NA_real_)
  expect_match(empty$warning, "undefined")
})

test_that("a point that misses a decimal bound by rounding is on it", {
  expect_identical(bt_on_bounds(c(.1^2, .3, .01 + 1e-9, Inf), c(-Inf, .01)), c(.01, .3, .01 + 1e-9, Inf))
  expect_equal(bt_partition_cells(c(.2, .5), c(.7, .5), c(.1, 0)), c(.2, .1, .2, 0, .5))
  expect_error(bt_partition_cells(c(.1, .6), c(.9, .4), 0), "at each threshold")
  point <- function(x, ...) bt_law_probability(prior("point", list(x)), ...)$atom
  expect_identical(c(point(.1^2, .01), point(.1, 0, scale = 3, offset = -.3), point(1e-14, 0)), c(1, 1, 0))
  # One threshold in two notations
  source <- hypothesis_source(prior_atom = .5)
  log_bf <- function(statement) bt_hypothesis(statement, source)$tests[[1L]]$log_bf
  expect_equal(log_bf("-1 < x < .3 | x > (.1 + .2)"), log_bf("-1 < x < .3 | x > .3"))
})

test_that("constants of a statement cancel", {
  source <- hypothesis_source(prior_atom = .6)
  bf <- function(statement) exp(bt_hypothesis(statement, source)$tests[[1L]]$log_bf)
  for (statement in c(".3 < x + .1 + .2 < .5", "0 < x + .1 + .2 - .3 < .2", ".3 - .1 - .2 < x < .2", "(.3 < x + .1 + .2) & (x + .1 + .2 < .5)")) {
    expect_equal(bf(statement), bf("0 < x < .2"))
  }
})

test_that("a stalled chain is visible in the error of posterior odds", {
  # Each chain supplies one half of the conditional observations, interleaved
  # with exclusions. The two chain means of the log odds score are -2 and 2.
  keep <- rep(c(TRUE, FALSE), 400)
  inside <- rep(c(FALSE, TRUE), each = 200)
  left <- list(kind = "region", q = .5, indicator = inside,
               event = keep, chain = rep(1:2, each = 400))
  right <- left
  right$indicator <- !inside
  expect_equal(.evidence_error_pct(left, right), 200)
  expect_equal(.evidence_error_pct(left, left), 0)
  right$chain <- rev(right$chain)
  expect_error(.evidence_error_pct(left, right), "aligned posterior draws")
})
