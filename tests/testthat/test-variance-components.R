test_that("a uniform partition retains the coordinates of the random intercepts", {
  design <- bt_design(~ x, data.frame(x = 1:6))
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(), design, c(x = 1),
                         list(g = "random_intercept", h = "random_intercept", i = "random_intercept"))
  ids <- budget$weights$random_intercept
  expect_length(ids, 2L)
  expect_equal(p$priors[[ids[1L]]]$parameters, list(alpha = 1, beta = 2))
  expect_equal(p$priors[[ids[2L]]]$parameters, list(alpha = 1, beta = 1))
  draws <- matrix(c(.4, .3, .25, .6), nrow = 1L, dimnames = list(NULL, c(budget$total, budget$parts, ids)))
  values <- bt_program_values(p, draws)
  fraction <- budget$leaves$fraction[!is.na(budget$leaves$block)]
  expect_equal(vapply(fraction, function(id) values[[id]], 0, USE.NAMES = FALSE), c(.25, .45, .30))
})
