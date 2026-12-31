test_that("only the declared spline removes the weighted training line", {
  skip_if_not_installed("mgcv")
  d <- data.frame(x = c(-3, -1, 0, 2, 3, 5, 6, 8, 10))
  w <- c(2, 1, 0, 5, 1, 3, 2, 1, 4)
  build <- function(mode) bt_design(~ s(x, k = 5, bs = "cr"), d, scale = FALSE,
                                    formula_parsing = mode, weights = w)
  full <- build("R")
  curved <- startsWith(full$terms, "smooth(")
  moments <- function(design) crossprod(cbind(1, d$x), w * design$matrix[, curved])
  # A second projection would leave an already projected reference unchanged.
  expect_gt(max(abs(moments(full))), 1e-8)
  expect_lt(max(abs(moments(build("declared")))), 1e-8)
})

test_that("ordered bridge logits recover increments in fitted level order", {
  d <- bt_design(~ 0 + f, data.frame(f = ordered(1:4)), contrast = "cumulative")
  law <- prior_ordered(prior("point", list(2)), list(alpha = c(2, 3, 4)))
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }", list(y = 1:4), list(f = law))
  p <- c(.2, .3, .5)
  draw <- matrix(c(2 * p, 2, p), 1, dimnames = list(NULL,
    c(d$ids, "ordered_total[1]", paste0("ordered_share_1[", 1:3, "]"))))
  mapped <- .structured_bridge(model$structured, model$priors, draw[, d$ids, drop = FALSE], draw)
  target <- list(mapping = mapped$mapping, constants = c("ordered_total[1]" = 2))
  # Independent odds for the first share and the second share of the remainder.
  logits <- matrix(log(c(1/4, 3/5)), 1, dimnames = list(NULL, mapped$logits))
  actual <- .bridge_values(logits, target)
  expect_equal(colnames(actual), d$ids)
  expect_equal(as.numeric(actual), 2 * p)
})
