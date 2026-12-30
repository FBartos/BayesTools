test_that("model probabilities retain structural zeros and repeated evidence", {
  x <- structure(list(logml=c(-1e5,-1e5+2)),class="bt_bridge_result")
  y <- structure(list(logml=c(-1e5-2,-1e5+1)),class="bt_bridge_result")
  expect_equal(logml(x),-1e5+1)
  expect_equal(bf(x,y,log=TRUE)$bf,c(2,1))
  expect_equal(bayes_factor(x,y)$bf_median_based,exp(1.5))
  expect_equal(unname(post_prob(x,y)[,1]),plogis(c(2,1)))
  expect_equal(post_prob(1e6,-1e6,prior_prob=c(0,1),model_names=c("A","B")),c(A=0,B=1))
  expect_error(post_prob(x,y,prior_prob=c(0,0)),class="bt_bridge_error")
})

test_that("a numeric vector contains models, repetitions require a bridge record", {
  expect_equal(post_prob(c(-2,-3),model_names=c("A","B")),c(A=plogis(1),B=plogis(-1)))
  z <- exp(c(-2,-1,-3,-4))
  expect_equal(unname(post_prob(c(-2,-1),c(-3,-4))),z/sum(z))
  expect_equal(unname(post_prob(-2,-3)),c(plogis(1),plogis(-1)))
})

test_that("BayesTools dispatch owns the output while retaining comparison classes", {
  x <- bf(-1,-2)
  y <- bf(c(-1,-1.2),c(-2,-2.1))
  expect_s3_class(x,"bt_bf")
  expect_s3_class(x,"bf_default")
  expect_s3_class(y,"bt_bf_repetitions")
  expect_s3_class(y,"bf_bridge_list")
  expect_equal(as.data.frame(x)$value,exp(1))
  expect_equal(as.data.frame(y)$value[1:2],exp(c(1,.9)))
})

test_that("bt_format_bf and print.bt_bf support adaptive magnitude tiers, reciprocal < 1, bounds, and options", {
  # Default adaptive magnitude tiers (digits = NULL):
  # (0, 1) -> reciprocal 1/<tier> (avoiding 1/1.000); [1,10)->3dp; [10,100)->2dp; [100,1000)->1dp; [1000,1e5)->0dp; >=1e5 -> 3dp sci
  expect_identical(
    bt_format_bf(c(0, 0.9999, 0.5, 0.1683, 0.1, 1 / 13.409, 1 / 66.568, 1 / 200, 1 / 2999, 1 / 1523000,
                   1, 1.525, 15.24456, 318.149, 2999, 1523000, NA_real_, Inf)),
    c("0", "1.000", "1/2.000", "1/5.942", "1/10.00", "1/13.41", "1/66.57", "1/200.0", "1/2999", "1/(1.523 x 10^6)",
      "1.000", "1.525", "15.24", "318.1", "2999", "1.523 x 10^6", "-", "Inf")
  )
  # Tier promotion across exact boundaries (no 10.000, 100.00, 1000.0, or 100000 when scientific = TRUE)
  expect_identical(
    bt_format_bf(c(9.9996, 99.996, 999.96, 99999.6, 100000, 99999.4)),
    c("10.00", "100.0", "1000", "1.000 x 10^5", "1.000 x 10^5", "99999")
  )
  expect_identical(
    bt_format_bf(1 / c(9.9996, 99.996, 999.96, 99999.6)),
    c("1/10.00", "1/100.0", "1/1000", "1/(1.000 x 10^5)")
  )
  expect_identical(bt_format_bf(c(0.9999, 0.9999), bound = c("<", ">")), c("<1.000", ">1/1.001"))
  # Outward bound rounding for direct and reciprocal bounds + provenance preventing double jitter
  expect_identical(
    bt_format_bf(c(14999.7, 1 / 14999.7, 13.4096, 1 / 13.4096, 150000, NA_real_),
                 bound = c(">", "<", ">", "<", ">", ">")),
    c(">14999", "<1/14999", ">13.40", "<1/13.40", ">1.500 x 10^5", "-")
  )
  expect_identical(
    bt_format_bf(c(14000 - 1e-8, 1 / (14000 - 1e-8)),
                 bound = c(">", "<"),
                 bound_provenance = data.frame(num = c(14000, 1), den = c(1, 14000))),
    c(">14000", "<1/14000")
  )
  # Explicit fixed digits override, scientific = FALSE, and log scale
  expect_identical(bt_format_bf(c(1523000, 2999, 1 / 2999), digits = 2L),
                   c("1.52 x 10^6", "2999.00", "1/2999.00"))
  expect_identical(bt_format_bf(c(1523000, 1 / 1523000), scientific = FALSE),
                   c("1523000", "1/1523000"))
  expect_identical(bt_format_bf(c(0.0001, -0.0001, 1523000), log = TRUE),
                   c("0.000", "0.000", "1523000.000"))
  expect_identical(bt_format_bf(c(log(14999), -log(14999)), log = TRUE, bound = c(">", "<")),
                   c(">9.615", "<-9.615"))
  # Negative linear BF refused; subnormal positive double does not overflow
  expect_error(bt_format_bf(-1), class = "bt_bridge_error")
  expect_match(bt_format_bf(5e-324), "^1/\\([0-9]+\\.[0-9]{3} x 10\\^323\\)$")
  # print.bt_bf, print.bt_bf_repetitions, and print.bt_bridge_result handle standard print dots
  expect_output(print(bf(log(15.24456), 0)), "^BF10 = 15\\.24$")
  expect_output(print(bf(log(15.24456), 0), quote = FALSE), "^BF10 = 15\\.24$")
  expect_output(print(bf(log(12345), 0), big.mark = ","), "^BF10 = 12,345$")
  expect_output(print(bf(log(12345.67), 0), digits = 3L, big.mark = ".", decimal.mark = ","), "^BF10 = 12\\.345,670$")
  expect_output(print(bf(log(1523000), 0), decimal.mark = ","), "^BF10 = 1,523 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0)), "^BF10 = 1\\.523 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0), digits = 2L), "^BF10 = 1\\.52 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0), scientific = FALSE), "^BF10 = 1523000$")
  expect_output(print(bf(2.724, 0, log = TRUE)), "^log\\(BF10\\) = 2\\.724$")
  rep_bf <- bf(c(log(1523000), log(2000000)), c(0, 0))
  out_rep <- capture.output(print(rep_bf, digits = 2L, quote = FALSE))
  expect_true(any(grepl("^BF10 \\(2 repetitions\\)$", out_rep)))
  expect_true(any(grepl("1\\.52 x 10\\^6", out_rep)))
  expect_true(any(grepl("^Median-based BF10 = ", out_rep)))
  br <- structure(list(diagnostics = data.frame(repetition = 1L, logml = -1.2345, converged = TRUE)),
                  class = "bt_bridge_result")
  expect_no_error(capture.output(print(br, row.names = FALSE)))
  expect_true(any(grepl("-1\\b", capture.output(print(br, digits = 0L)))))
  expect_true(any(grepl("-1\\.23\\b", capture.output(print(br, digits = 2L)))))
})
