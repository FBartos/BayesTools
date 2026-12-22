test_that("the medical registry retains its exact calibration and source provenance", {
  expect_length(prior_informed_medicine_names, 57L)
  expect_identical(anyDuplicated(.informed_key(prior_informed_medicine_names)), 0L)
  counts <- c(smd = 47L, logor = 54L, logrr = 54L, rd = 54L, loghr = 1L)
  for (measure in names(counts)) {
    for (role in c("effect", "heterogeneity")) {
      entries <- lapply(prior_informed_medicine_names, function(name) {
        tryCatch(prior_informed(name, role, measure),
                 BayesTools_informed_unavailable = function(e) NULL)
      })
      present <- !vapply(entries, is.null, logical(1))
      expected <- counts[[measure]] -
        as.integer(role == "heterogeneity" && measure %in% c("rd", "logor", "logrr"))
      expect_identical(sum(present), expected)
      centers <- vapply(entries[present], function(law) bt_quantile(law, .5), 0)
      expect_true(all(is.finite(centers)))
      if (role == "heterogeneity") expect_true(all(centers > 0))
      ids <- vapply(entries[present], function(law) attr(law, "provenance")$name, "")
      expect_identical(ids, prior_informed_medicine_names[present])
    }
  }
  effect <- prior_informed(" Air-ways ", "Effect")
  expect_equal(effect$parameters, list(location = 0, scale = .38, df = 6))
  expect_equal(bt_log_density(effect, .19), stats::dt(.5, 6, log = TRUE) - log(.38))
  expect_equal(prior_informed("Airways", "heterogeneity")$parameters, list(shape = 2.02, scale = .28))
  expect_equal(prior_informed("Airways", "effect", "logOR")$parameters, list(location = 0, scale = .37, df = 2))
  expect_equal(prior_informed("Airways", "heterogeneity", "logRR")$parameters, list(shape = 1.36, scale = .15))
  rd <- prior_informed("Airways", "heterogeneity", "RD")
  expect_equal(rd$parameters, list(mean = 0, sd = .099))
  expect_equal(rd$lower, 0)
  expect_equal(bt_log_density(rd, 0), log(2) + stats::dnorm(0, sd = .099, log = TRUE))
  expect_identical(attr(rd, "provenance")$source, "bartos2023empirical")
  expect_equal(prior_informed("Cochrane", "effect", "logHR")$parameters, list(location = 0, scale = .13, df = 2))
  expect_equal(prior_informed("Cochrane", "heterogeneity", "logHR")$parameters, list(shape = 2.42, scale = .3))
})

test_that("absent field or parameter calibrations give a clear failure", {
  expect_error(prior_informed("Airways"), class = "BayesTools_invalid_law")
  expect_error(prior_informed("Airways", "effect", "logHR"), class = "BayesTools_informed_unavailable")
  expect_error(prior_informed("Childhood Cancer", "heterogeneity", "logRR"),
               class = "BayesTools_informed_unavailable")
  expect_error(prior_informed("not a field", "effect"), class = "BayesTools_invalid_law")
  expect_error(prior_informed("Airways", "tau"), class = "BayesTools_invalid_law")
  expect_error(prior_informed("Airways", "effect", "RR"), class = "BayesTools_invalid_law")
})

test_that("psychology specifications include the original location and support", {
  prior <- prior_informed("Oosterwijk")
  expect_equal(prior$parameters, list(location = .35, scale = .102, df = 3))
  expect_equal(prior$lower, 0)
  expect_equal(prior_informed("van Erp")$parameters, list(shape = 1, scale = .15))
  expect_equal(bt_cdf(prior, 0), 0)
  expect_identical(attr(prior, "provenance")$field, "psychology")
})
