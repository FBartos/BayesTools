test_that("a uniform partition retains the coordinates of the random intercepts", {
  design <- bt_design(~ x, data.frame(x = 1:6))
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(), design, c(x = 1),
                         list(g = "random_intercept", h = "random_intercept", i = "random_intercept"))
  ids <- budget$weight_ids$random_intercept
  expect_length(ids, 2L)
  expect_equal(p$priors[[ids[1L]]]$parameters, list(alpha = 1, beta = 2))
  expect_equal(p$priors[[ids[2L]]]$parameters, list(alpha = 1, beta = 1))
  draws <- matrix(c(.4, .3, .25, .6), nrow = 1L, dimnames = list(NULL, c(budget$total, budget$parts, ids)))
  values <- bt_program_values(p, draws)
  fraction <- budget$leaves$fraction[!is.na(budget$leaves$block)]
  expect_equal(vapply(fraction, function(id) values[[id]], 0, USE.NAMES = FALSE), c(.25, .45, .30))
})

test_that("a Bernoulli random intercept is distinct from grouped and weighted terms", {
  d <- data.frame(x = seq_len(8), g = rep(1:4, each = 2))
  design <- bt_design(~ x, d)
  rows <- function(trials = NULL, z = rep(1, 8), family = "logit") {
    bt_latent_gaussian(design, rep(0:1, 4), family, trials = trials,
                       random = list(g = list(Z = matrix(z), group = d$g)))$bernoulli_intercept
  }
  expect_true(rows())
  expect_false(rows(c(2, rep(1, 7))))
  expect_false(rows(z = d$x))
  expect_false(rows(family = "probit"))
})

test_that("a weighted partition keeps its concentrations outside the uniform sampler", {
  design <- bt_design(~ x, data.frame(x = 1:6))
  for (weight in c(.25, 2)) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(weights = weight), design, c(x = 1),
                           list(g = "random_intercept", h = "random_intercept"))
    expect_equal(budget$weights, c(g = weight, h = weight))
    expect_null(budget$weight_ids$random_intercept)
  }
})
