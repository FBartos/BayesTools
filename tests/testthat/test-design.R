test_that("a constant design retains row counts without predictor columns", {
  d <- bt_design(~ 1, data.frame(row.names = 1:5))
  expect_s3_class(d, "bt_design")
  expect_true(environmentIsLocked(d))
  expect_identical(d$terms, "intercept")
  expect_identical(d$ids, "mu_intercept")
  expect_identical(unname(d$matrix), matrix(1, 5, 1))
  expect_identical(unname(bt_design_at(d, data.frame(row.names = 1:2))), matrix(1, 2, 1))
  expect_identical(dim(bt_grid(d, "intercept")), c(1L, 0L))
  expect_identical(unname(bt_basis(d)), matrix(1, 1, 1))
})

test_that("binary coding and the interaction translate both intercept and group", {
  dat <- data.frame(x = c(1, 3, 5, 7), g1 = factor(c("a", "b", "b", "a")))
  d <- bt_design(~ x * g1, dat)
  ids <- c("mu_intercept", "mu_x", "mu_g1", "mu_x__xXx__g1")
  expect_identical(d$terms, c("intercept", "x", "g1", "x:g1"))
  expect_identical(d$ids, ids)
  expect_identical(colnames(d$matrix), ids)
  expect_identical(d$levels, list(g1 = c("a", "b")))
  z <- (dat$x - 4) / sqrt(20 / 3)
  g <- c(-1, 1, 1, -1)
  expect_identical(unname(d$matrix[, "mu_g1"]), g)
  expect_equal(unname(d$matrix), unname(cbind(1, z, g, z * g)), tolerance = 1e-14)
  map <- bt_basis(d)
  expected <- diag(c(1, 1 / stats::sd(dat$x), 1, 1 / stats::sd(dat$x)))
  expected[1, 2] <- expected[3, 4] <- -4 / stats::sd(dat$x)
  expect_equal(unname(map), expected, tolerance = 1e-14)
  expect_identical(dimnames(map), list(ids, ids))
  ref <- bt_grid(d, "g1")
  expect_identical(as.character(ref$g1), c("a", "b"))
  expect_equal(ref$x, c(4, 4))
  expect_equal(unname(bt_design_at(d, ref)), cbind(c(1, 1), 0, c(-1, 1), 0))
})

test_that("factor coding preserves declared levels, scale and orientation", {
  f <- factor(c("lo", "hi", "hi"), levels = c("hi", "mid", "lo"))
  d <- bt_design(~ f, data.frame(f), prefix = "tau")
  expect_identical(d$ids, c("tau_intercept", "tau_f[1]", "tau_f[2]"))
  expect_identical(d$terms, c("intercept", "f", "f"))
  reference <- rbind(c(-sqrt(3) / 2, -.5), c(sqrt(3) / 2, -.5), c(0, 1))
  expect_equal(d$contrasts$f, reference, tolerance = 1e-14)
  expect_equal(unname(bt_design_at(d, bt_grid(d, "f"))[, -1]), reference)
  expect_equal(unname(bt_design_at(d, data.frame(f = "mid"))[, -1]), reference[2, ])
  for (k in 2:8) {
    group <- factor(seq_len(k))
    m <- bt_design(~ 0 + group, data.frame(group))$matrix
    expect_equal(unname(tcrossprod(m)), (diag(k) - 1 / k) * k / (k - 1), tolerance = 1e-14)
    expect_equal(unname(colSums(m)), numeric(k - 1L), tolerance = 1e-14)
  }
  expect_identical(bt_design(~ f, data.frame(f), contrast = "treatment")$contrasts$f,
                   diag(3)[, -1])
})

test_that("prediction uses frozen coding and training moments after serialization", {
  dat <- data.frame(x = c(1, 2, 3), g = c("red", "blue", "blue"))
  d <- bt_design(~ ., dat)
  saved <- unserialize(serialize(d, NULL))
  dat$x <- 100
  next_rows <- data.frame(g = factor(c("red", "blue"), levels = c("red", "blue")),
                          x = c(4, 0), unrelated = 10)
  expect_equal(unname(bt_design_at(saved, next_rows)), cbind(c(1, 1), c(2, -2), c(1, -1)))
  expect_identical(bt_design_at(saved, next_rows), bt_design_at(d, next_rows))
  expect_identical(saved$variables, c("x", "g"))
  expect_error(bt_design_at(d, data.frame(x = 1, g = "green")), class = "BayesTools_design_level")
  expect_error(bt_design_at(d, data.frame(x = NA_real_, g = "blue")), class = "BayesTools_design_input")
  expect_error(bt_design_at(d, data.frame(g = "red")), class = "BayesTools_design_input")
  expect_error(bt_design_at(d, data.frame(g = 1, x = 1)), class = "BayesTools_design_input")
})

test_that("grids hold other predictors at their declared reference settings", {
  dat <- data.frame(f = factor(c("b", "a", "b", "a"), levels = c("b", "a")),
                    h = factor(c("z", "x", "y", "x")), x = 2:5)
  d <- bt_design(~ x + f * h, dat, scale = FALSE)
  g <- bt_grid(d, "h")
  expect_equal(g$x, rep(3.5, 3))
  expect_identical(as.character(g$f), rep("b", 3))
  expect_identical(as.character(g$h), levels(dat$h))
  both <- bt_grid(d, "f:h")
  expect_equal(nrow(both), 6L)
  expect_true(all(table(both$f, both$h) == 1L))
  expect_equal(bt_grid(d, "x")$x, mean(dat$x) + (-1:1) * stats::sd(dat$x))
  expect_error(bt_grid(d, "z"), class = "BayesTools_design_input")
})

test_that("basis expansion agrees off the training support for crossed axes", {
  # The design has more columns than observations and x and y coincide.
  # Solving on the training rows alone cannot identify the map.
  dat <- data.frame(x = 2:7, y = 2:7, g = factor(rep(letters[1:3], 2)),
                    f = factor(rep(c("i", "ii"), each = 3)))
  held <- expand.grid(x = c(-1, 7), y = c(0, 3), g = levels(dat$g), f = levels(dat$f))
  codes <- c(f = "orthonormal", g = "meandif")
  d <- bt_design(~ x * y * g * f, dat, contrast = codes)
  raw <- bt_design(~ x * y * g * f, dat, scale = FALSE, contrast = codes)
  ref <- stats::model.matrix(~ x * y * g * f, held, contrasts.arg = list(
    g = sweep(stats::contr.helmert(3), 2L, sqrt(c(2, 6) * (2 / 3)), "/"),
    f = matrix(c(-1, 1), 2) / sqrt(2)
  ))
  expect_equal(as.vector(bt_design_at(raw, held)), as.vector(ref), tolerance = 1e-13)
  expect_equal(bt_design_at(raw, held) %*% bt_basis(d), bt_design_at(d, held), tolerance = 1e-12)
  expect_equal(unname(bt_basis(raw)), diag(ncol(ref)))
})

test_that("omitting the intercept never silently switches factor coding", {
  dat <- data.frame(x = 1:4, g = factor(c("a", "b", "a", "b")))
  factor_only <- bt_design(~ 0 + g, dat)
  expect_identical(factor_only$ids, "mu_g")
  expect_equal(unname(factor_only$matrix), matrix(c(-1, 1, -1, 1), 4))
  slopes <- bt_design(~ 0 + x, dat)
  basis <- bt_basis(slopes)
  expect_identical(rownames(basis), c("mu_x", "mu_intercept"))
  expect_equal(as.vector(basis), c(1, -mean(dat$x)) / sd(dat$x))
  dat$z <- c(2, 1, 3, 5)
  crossed <- bt_design(~ 0 + x * z, dat)
  unscaled <- bt_design(~ 0 + x * z, dat, scale = FALSE)
  expect_equal(cbind(unscaled$matrix, 1) %*% bt_basis(crossed), crossed$matrix, tolerance = 1e-12)
  expect_error(bt_basis(bt_design(~ x:g, dat)), class = "BayesTools_design_basis_unavailable")
  expect_identical(unname(bt_basis(bt_design(~ 0 + x, dat, scale = FALSE))), matrix(1))
  d <- bt_design(~ 0 + g * x, dat, contrast = "independent")
  raw <- bt_design(~ 0 + g * x, dat, contrast = "independent", scale = FALSE)
  expect_equal(raw$matrix %*% bt_basis(d), d$matrix, tolerance = 1e-14)
  expect_identical(d$ids, c("mu_g[1]", "mu_g[2]", "mu_x", "mu_g__xXx__x[1]", "mu_g__xXx__x[2]"))
})

test_that("the original design completes the lower-order terms of shifted interactions", {
  set.seed(1)
  dat <- data.frame(x = rnorm(20, 2), z = rnorm(20, -1, 3), g = gl(4, 5, labels = letters[1:4]), h = gl(2, 1, 20))
  for (formula in list(~ x:z, ~ z + x:z:g, ~ x + g:x, ~ 0 + x, ~ 0 + x:z, ~ x * z * g, ~ g, ~ 1, ~ h:x, ~ g:h:x + g:h, ~ 0 + g:x)) {
    for (contrast in c("meandif", "treatment", "independent")) for (parsing in c("declared", "R")) {
      d <- bt_design(formula, dat, contrast = contrast, formula_parsing = parsing, weights = rep(1:2, 10))
      out <- bt_original_design(d, dat)
      expect_equal(unname(out$design$matrix %*% out$basis), unname(d$matrix), tolerance = 1e-12)
      expect_identical(dimnames(out$basis), list(out$design$ids, d$ids))
      expect_true(all(out$design$center == 0))
      expect_identical(out$design$coding, parsing)
    }
  }
  # Terms with contrasts of their own keep them, also in a reordered interaction.
  d <- bt_design(~ g + z:x:g, dat, contrast = "meandif", formula_parsing = "R", term_contrasts = c("g:z:x" = "independent"))
  out <- bt_original_design(d, dat)
  expect_equal(unname(out$design$matrix %*% out$basis), unname(d$matrix), tolerance = 1e-12)
  expect_identical(out$design$ids[1:4], c("mu_intercept", "mu_g[1]", "mu_g[2]", "mu_g[3]"))
  flag <- transform(dat, flag = x > 2)
  d <- bt_design(~ flag:z, flag, formula_parsing = "R")
  out <- bt_original_design(d, flag)
  expect_equal(unname(out$design$matrix %*% out$basis), unname(d$matrix), tolerance = 1e-12)
  expect_identical(bt_original_design(bt_design(~ z + z:x, dat), dat)$design$ids,
                   c("mu_intercept", "mu_z", "mu_x", "mu_z__xXx__x"))
  d <- bt_design(~ x * z, dat)
  expect_identical(bt_original_design(d, dat)$basis, bt_basis(d))
  other <- function(f) { dat$g <- f; dat }
  factors <- bt_design(~ x:g, dat)
  for (wrong in list(dat[-1, ], dat[20:1, ], transform(dat, x = 2 * x - mean(x)))) {
    expect_error(bt_original_design(d, wrong), "training data", class = "BayesTools_design_input")
  }
  # The columns of a completed basis are the same after a change of units.
  for (formula in list(~ x:z, ~ x:g)) {
    expect_error(bt_original_design(bt_design(formula, dat), transform(dat, x = 2 * x + 10)), "training data", class = "BayesTools_design_input")
  }
  expect_error(bt_original_design(factors, other(factor(dat$g, letters[4:1]))), "training data", class = "BayesTools_design_input")
  expect_error(bt_original_design(bt_design(~ g, dat), other(factor(dat$g, labels = LETTERS[1:4]))), "training data", class = "BayesTools_design_input")
})

test_that("predictors can be scaled without centering them", {
  set.seed(1)
  dat <- data.frame(x = rnorm(20, 2), z = rnorm(20, -1, 3), g = gl(4, 5, labels = letters[1:4]))
  for (formula in list(~ x:g, ~ 0 + x, ~ x * z * g)) for (parsing in c("declared", "R")) {
    d <- bt_design(formula, dat, center = FALSE, formula_parsing = parsing)
    expect_identical(d$center, c(x = 0, z = 0)[names(d$center)])
    expect_equal(d$scale, vapply(dat[names(d$scale)], stats::sd, 0))
    # The columns are those of the unscaled design in other units.
    raw <- bt_design(formula, dat, scale = FALSE, formula_parsing = parsing)
    expect_equal(bt_basis(d), diag(diag(bt_basis(d)), length(d$ids)), ignore_attr = TRUE)
    expect_equal(raw$matrix %*% bt_basis(d), d$matrix, tolerance = 1e-12)
    expect_identical(bt_original_design(d, dat)$design$ids, d$ids)
  }
  d <- bt_design(~ x:g, dat, scale = FALSE, center = TRUE)
  expect_equal(unname(colMeans(bt_design(~ x, dat, scale = FALSE, center = TRUE)$matrix)), c(1, 0), tolerance = 1e-12)
  out <- bt_original_design(d, dat)
  expect_equal(unname(out$design$matrix %*% out$basis), unname(d$matrix), tolerance = 1e-12)
  expect_error(bt_design(~ x, dat, center = NA), class = "BayesTools_design_input")
})

test_that("invalid predictor declarations fail before evaluating any expression", {
  x <- 1:3
  d <- data.frame(y = 3:1)
  expect_error(bt_design(~ x, d), class = "BayesTools_design_input")
  expect_error(bt_design(~ foo(y), d), class = "BayesTools_design_function")
  expect_error(bt_design(~ 0, d), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, d, prefix = "9mu"), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, d, scale = NA), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, d, contrast = "unknown"), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, data.frame(y = c(2, 2))), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, data.frame(y = c(2, Inf))), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, data.frame(y = factor("a"))), class = "BayesTools_design_input")
  expect_error(bt_design(~ y, data.frame(y = c("a", NA))), class = "BayesTools_design_level")
  expect_error(bt_design_at(list(), d), class = "BayesTools_design_input")
})

test_that("exported contrast constructors match bt_design bases and validate inputs", {
  for (k in 2:6) {
    levels <- letters[seq_len(k)]
    orth <- contr.orthonormal(levels)
    md <- contr.meandif(k)
    expect_equal(crossprod(orth), diag(k - 1L), tolerance = 1e-12)
    expect_equal(rowSums(md^2), rep(1, k), tolerance = 1e-12)
    expect_equal(colSums(orth), rep(0, k - 1L), tolerance = 1e-12)
    expect_equal(colSums(md), rep(0, k - 1L), tolerance = 1e-12)
    expect_identical(contr.independent(levels), diag(k))
    expect_identical(contr.orthonormal(k, FALSE), diag(k))
    expect_identical(contr.meandif(levels, FALSE), diag(k))
    expect_identical(unname(bt_design(~ g, data.frame(g = factor(levels)), contrast = "orthonormal")$contrasts$g), orth)
    expect_identical(unname(bt_design(~ g, data.frame(g = factor(levels)), contrast = "meandif")$contrasts$g), md)
  }
  expect_identical(contr.independent(1), diag(1L))
  expect_identical(contr.independent("a"), diag(1L))
  expect_identical(contr.cumulative(c("lo", "mid", "hi")), cbind(c(0, 1, 1), c(0, 0, 1)))
  expect_identical(contr.monotonic(3), cbind(1, c(0, 1, 1), c(0, 0, 1)))
  expect_identical(contr.monotonic(1), matrix(1))
  expect_error(contr.cumulative(1), class = "BayesTools_design_input")
  expect_error(contr.independent(0), class = "BayesTools_design_input")
  expect_error(contr.orthonormal(1), class = "BayesTools_design_input")
  expect_error(contr.meandif("a"), class = "BayesTools_design_input")
  expect_error(contr.independent(3, NA), class = "BayesTools_design_input")
  expect_error(contr.meandif(matrix(1:4, 2, 2)), class = "BayesTools_design_input")
})

test_that("plain numeric AsIs predictor columns are accepted as continuous inputs", {
  df <- data.frame(x = I(c(1, 2, 3, 4)), g = factor(c("a", "b", "a", "b")))
  d_asis <- bt_design(~ x + g, df)
  d_plain <- bt_design(~ x + g, data.frame(x = c(1, 2, 3, 4), g = df$g))
  expect_equal(d_asis$matrix, d_plain$matrix)
  expect_equal(d_asis$center, d_plain$center)
  expect_equal(d_asis$scale, d_plain$scale)
  df_bad <- data.frame(g = factor(c("a", "b")))
  df_bad$x <- I(list(1, 2))
  expect_error(bt_design(~ x, df_bad), class = "BayesTools_design_input")
})

test_that("a design with redundant or logical columns has original units", {

  set.seed(3)
  dat <- expand.grid(f = letters[1:3], h = LETTERS[1:2], rep = 1:4)
  dat$g <- factor(rep_len(1:4, nrow(dat)))
  dat$x <- stats::rnorm(nrow(dat), 2)
  dat$flag <- rep(c(TRUE, FALSE, TRUE), length.out = nrow(dat))
  held <- transform(dat[c(2, 9, 20), ], x = c(0, 1, -3), flag = c(FALSE, TRUE, FALSE))
  agree <- function(d, new = held, training = dat) {
    out <- bt_original_design(d, training)
    expect_equal(bt_design_at(out$design, new) %*% out$basis, bt_design_at(d, new), tolerance = 1e-8, ignore_attr = TRUE)
  }
  # the indicators of f:h sum to the intercept
  for (contrast in c("treatment", "meandif", "orthonormal")) agree(bt_design(~ f:h + g:x, dat, contrast = contrast, formula_parsing = "R"))
  # the centered interaction moves into the indicators of its factor
  agree(bt_design(~ f * x, dat, formula_parsing = "R", term_contrasts = c(f = "independent")))
  agree(bt_design(~ flag:x, dat, formula_parsing = "R"))
  for (formula in list(~ 0 + flag, ~ 1 + flag, ~ 1 + flag * x)) agree(bt_design(formula, dat, formula_parsing = "R", random = TRUE))
  agree(bt_design(~ ., dat[c("f", "x")], formula_parsing = "R", term_contrasts = c(f = "orthonormal")), training = dat[c("f", "x")])
})

test_that("the coefficients of reference levels that a formula fixes at zero are listed", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), x = 1:3)
  zero <- function(formula, contrast = "treatment", ...) {
    as.list(bt_reference_zero(bt_design(formula, d, contrast = contrast, ...))[c("term", "factor", "reference", "omitted")])
  }
  expect_identical(zero(~ f + f:x), list(term = "f:x", factor = "f", reference = "a", omitted = "x"))
  expect_identical(zero(~ 0 + f), list(term = "f", factor = "f", reference = "a", omitted = "intercept"))
  expect_identical(zero(~ f:h)[2:4], list(factor = c("f", "h"), reference = c("a", "u"), omitted = c("h", "f")))
  none <- list(~ f * x, ~ f * h * x, ~ x:f + x, ~ x)
  for (formula in none) expect_length(zero(formula)$term, 0L)
  expect_length(zero(~ f + f:x, "meandif")$term, 0L)
  expect_length(zero(~ f + f:x, "independent")$term, 0L)
  expect_length(zero(~ f + f:x, formula_parsing = "R")$term, 0L)
  # The listed slope is zero: the design has none for the first level.
  design <- bt_design(~ f + f:x, d, contrast = "treatment")
  expect_true(all(design$matrix[d$f == "a", design$terms == "f:x"] == 0))
})

test_that("the rounding of a design bounds the error of its entries", {
  data  <- data.frame(x = c(.1, .3, .6, .8), w = 1:4, g = factor(c("a", "b", "c", "a")))
  data$y <- 1 - data$x
  exact <- bt_design(~ w * g, data, scale = FALSE, contrast = "treatment")
  expect_identical(max(bt_design_rounding(exact, data)), 0)
  plain <- bt_design(~ x + y, data, scale = FALSE)
  bound <- bt_design_rounding(plain, data)
  expect_identical(dim(bound), dim(plain$matrix))
  expect_identical(max(bound[, 1]), 0)
  # 1 - x - y is zero apart from the rounding of x and y.
  rest <- abs(drop(plain$matrix %*% c(1, -1, -1)))
  expect_true(all(rest <= rowSums(bound)) && max(bound) < 1e-14)
})

test_that("the rounding of a predictor follows its operations", {
  data <- data.frame(year = 2000 + c(.1, .2, .3, 5), time = c(0, 1, 2, 87600) / 87600, n = 1:4, g = factor(c("a", "b", "a", "b")))
  bound <- function(formula, ...) bt_design_rounding(bt_design(formula, data, ...), data)
  # The difference of two years has the rounding of a year, and a power of a small time a small one.
  year <- bound(~ 0 + I(year - 2000), scale = FALSE, center = FALSE)
  expect_true(all(abs((data$year - 2000) - c(.1, .2, .3, 5))[1:3] <= year[1:3]) && max(year) < 1e-11)
  cube <- bound(~ 0 + I(time^3), scale = FALSE, center = FALSE)
  expect_true(all(cube[2:3] > 0) && all(cube[1:3] < 1e-28))
  # Whole results of whole numbers are exact.
  expect_identical(max(bound(~ 0 + I(n^2 - 3 * n), scale = FALSE, center = FALSE)), 0)
  for (formula in list(~ log(time + 1), ~ poly(year, 2), ~ I(ifelse(n > 2, year / 3, -time)), ~ exp(-time) + sqrt(time), ~ pmin(time, .5) + scale(year), ~ cut(n, c(0, 2, 5)), ~ ns(time, 2), ~ s(n, k = 3))) {
    expect_no_warning(now <- bound(formula))
    expect_true(all(is.finite(now) & now >= 0) && max(now) < 1e-10)
  }
  expect_true(all(bound(~ g, contrast = "treatment", center = "columns")[, 2] > 0))
  # Steps, branches that a row does not select and exact rows keep the differences between rows.
  data <- data.frame(month = c(12, 18, 24, 30), x = c(-1, 0, 1, 4))
  forms <- list(~ 0 + I((month / 12) %% 1), ~ 0 + I(month %% 12), ~ 0 + I((month / 12) %% .5), ~ 0 + I((month / 7) %% 1), ~ 0 + ifelse(x > 0, sqrt(x), 0), ~ 0 + ifelse(x > 0, log(x + 1), 0),
                ~ 0 + ifelse(x > 0, 1 / x, 0), ~ 0 + I(ifelse(x > 0, log(x), 0)^2), ~ 0 + ifelse(x == 0, 1, sin(x) / x), ~ 0 + round(month / 7, 1))
  for (formula in forms) {
    now <- bound(formula, scale = FALSE, center = FALSE)
    expect_true(all(is.finite(now) & now >= 0) && max(now) < 1e-14)
    expect_identical(bt_design_rounding(bt_design(formula, data, scale = FALSE, center = FALSE), data[2L, ])[1L], now[2L])
  }
  expect_identical(max(bound(forms[[2L]], scale = FALSE, center = FALSE)), 0)
  expect_identical(bound(forms[[1L]], scale = FALSE, center = FALSE)[c(1, 3)], c(0, 0))
  # Two rounded predictors that are proportional
  twice <- data.frame(x = c(1, 2, 3) / 10)
  expect_gt(bt_design_rounding(bt_design(~ 0 + ifelse(x > .2, .1 * 3, 0), twice, scale = FALSE, center = FALSE), twice)[3L], 0)
  data <- data.frame(n = 1:4, g = factor(c("a", "b", "a", "b")))
  design <- bt_design(~ n + g, data, contrast = "treatment")
  expect_error(bt_design_rounding(design, data["n"]), class = "BayesTools_design_input")
  expect_error(bt_design_rounding(design, transform(data, g = "c")), class = "BayesTools_design_level")
})
