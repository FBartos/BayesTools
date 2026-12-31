test_that("centered coordinates recover the declared level effects", {
  effects <- c(-2, 1, -3, 4)
  j <- 1:3
  gaps <- effects[-1] - cumsum(effects)[j] / j
  for (delta in c(1, 3/4)) {
    C <- if (delta == 1) contr.orthonormal(4) else contr.meandif(4)
    coefficient <- gaps * sqrt(delta * j / (j + 1))
    expect_equal(drop(C %*% coefficient), effects)
    expect_equal(tcrossprod(C), (diag(4) - 1/4) / delta)
  }
})

test_that("frequency scaling and promoted slopes agree with explicit replication", {
  data <- data.frame(g = factor(c("a", "b", "a", "c")), x = c(2, 8, 3, 5))
  w <- c(2, 0, 3, 1)
  x <- rep(data$x, w)
  design <- bt_design(~ g + g:x, data, weights = w, contrast = "treatment", formula_parsing = "R")
  b <- c(.7, -.1, .3, 1, -2, 3)
  new <- data.frame(g = c("b", "a", "c"), x = c(6, -1, 7))
  cell <- function(g, value) {
    c(a = .7, b = .6, c = 1)[g] + c(a = 1, b = -2, c = 3)[g] * (value - mean(x)) / sd(x)
  }
  original <- bt_original_design(design, data)
  raw <- bt_design_at(original$design, new)
  expect_equal(as.numeric(raw %*% original$basis %*% b), unname(cell(new$g, new$x)))
  cells <- vapply(letters[1:3], cell, numeric(3), value = new$x)
  expect_equal(as.numeric(bt_design_at(design, new, average = "g") %*% b), rowMeans(cells))
})

test_that("the penalized columns remove the weighted projection on the training line", {
  skip_if_not_installed("mgcv")
  d <- data.frame(x = c(-3, -1, 0, 2, 3, 5, 6, 8, 10))
  w <- c(2, 1, 0, 5, 1, 3, 2, 1, 4)
  new <- data.frame(x = c(-2, .5, 9))
  build <- function(mode) bt_design(~ s(x, k = 5, bs = "cr"), d, scale = FALSE,
                                    formula_parsing = mode, weights = w)
  full <- build("R")
  curved <- startsWith(full$terms, "smooth(")
  A <- cbind(1, d$x)
  W <- diag(w)
  projection <- cbind(1, new$x) %*% solve(t(A) %*% W %*% A) %*% t(A) %*% W
  expected <- bt_design_at(full, new)[, curved] - projection %*% full$matrix[, curved]
  expect_equal(bt_design_at(build("declared"), new)[, curved], expected, tolerance = 1e-9)
})

test_that("the shared g map has the dense active covariance", {
  d <- data.frame(x = c(1, 2, 4, 8, 3), y = c(2, 1, 3, 4, 0), z = c(1, 3, 2, 7, 5))
  design <- bt_design(~ x + y + z, d, scale = FALSE)
  G <- .shared_gram(design, design$ids[-1])
  A <- as.matrix(d[c("x", "z")])
  center <- diag(5) - 1/5
  expected <- 5 * solve(t(A) %*% center %*% A)
  # Images of unit innovations give the columns of the covariance root.
  root <- t(.gram_whiten(diag(2), G[c(1, 3), c(1, 3)]))
  expect_equal(unname(tcrossprod(root)), unname(expected))
})

test_that("the ordered bridge density equals the simplex density times its Jacobian", {
  d <- bt_design(~ 0 + f, data.frame(f = ordered(1:4)), contrast = "cumulative")
  alpha <- c(2, 3, 4)
  law <- prior_ordered(prior("point", list(2)), list(alpha = alpha))
  model <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }", list(y = 1:4), list(f = law))
  p <- c(.2, .3, .5)
  draw <- matrix(c(2 * p, 2, p), 1, dimnames = list(NULL,
    c(d$ids, "ordered_total[1]", paste0("ordered_share_1[", 1:3, "]"))))
  mapped <- .structured_bridge(model$structured, model$priors, draw[, d$ids, drop = FALSE], draw)
  ids <- mapped$logits
  target <- list(ids = ids, logits = mapped$laws[ids], mapping = mapped$mapping,
                 constants = c("ordered_total[1]" = 2), callback = function(theta) 0)
  actual <- .bridge_log_target(mapped$block[, ids, drop = FALSE], target)
  density <- gamma(sum(alpha)) / prod(gamma(alpha)) * prod(p^(alpha - 1))
  expect_equal(exp(actual), density * prod(p))
})
