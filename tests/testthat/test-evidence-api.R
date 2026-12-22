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

test_that("bt_format_bf and print.bt_bf support scientific notation, digits, and missing values", {
  expect_identical(bt_format_bf(c(15.24456, 1523000, 100000, 99999.9999, 99999.999, 0.0001523, NA_real_, Inf)),
                   c("15.245", "1.523 x 10^6", "1.000 x 10^5", "1.000 x 10^5", "99999.999",
                     "1.523 x 10^-4", "-", "Inf"))
  expect_identical(bt_format_bf(1523000, digits = 2L), "1.52 x 10^6")
  expect_identical(bt_format_bf(1523000, digits = 3L, scientific = FALSE), "1523000.000")
  expect_identical(bt_format_bf(c(14999, 150000, NA_real_), bound = c(">", ">", ">")),
                   c(">14999.000", ">1.500 x 10^5", "-"))
  expect_identical(bt_format_bf(c(0.0001, -0.0001, 1523000), log = TRUE),
                   c("0.000", "0.000", "1.523 x 10^6"))
  # Astra P2 #1: small linear BFs keep scientific notation at digits = 3; positive '<' bounds never print <0.00
  expect_identical(bt_format_bf(0.0006, digits = 3L), "6.000 x 10^-4")
  expect_identical(bt_format_bf(0.0006, digits = 2L), "6.00 x 10^-4")
  expect_identical(bt_format_bf(0.000625, digits = 3L, bound = "<"), "<6.250 x 10^-4")
  expect_identical(bt_format_bf(0.002506, digits = 2L, bound = "<"), "<0.01")
  expect_identical(bt_format_bf(0.002506, digits = 2L, bound = c(Effect = "<")), "<0.01")
  expect_identical(bt_format_bf(0.0004, digits = 3L, scientific = FALSE, bound = "<"), "<0.001")
  # Astra P2 #3 & R2 #4/#6: print.bt_bf, print.bt_bf_repetitions, and print.bt_bridge_result handle standard print dots
  expect_output(print(bf(log(15.24456), 0)), "^BF10 = 15\\.245$")
  expect_output(print(bf(log(15.24456), 0), quote = FALSE), "^BF10 = 15\\.245$")
  expect_output(print(bf(log(12345), 0), big.mark = ","), "^BF10 = 12,345\\.000$")
  expect_output(print(bf(log(12345.67), 0), big.mark = ".", decimal.mark = ","), "^BF10 = 12\\.345,670$")
  expect_output(print(bf(log(1523000), 0), decimal.mark = ","), "^BF10 = 1,523 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0)), "^BF10 = 1\\.523 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0), digits = 2L), "^BF10 = 1\\.52 x 10\\^6$")
  expect_output(print(bf(log(1523000), 0), scientific = FALSE), "^BF10 = 1523000\\.000$")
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
