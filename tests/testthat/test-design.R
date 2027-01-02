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
  agree(bt_design(~ flag:x, dat, formula_parsing = "R"))
  for (formula in list(~ 0 + flag, ~ 1 + flag, ~ 1 + flag * x)) agree(bt_design(formula, dat, formula_parsing = "R", random = TRUE))
  agree(bt_design(~ ., dat[c("f", "x")], formula_parsing = "R", contrast = c(f = "orthonormal")), training = dat[c("f", "x")])
})

test_that("the effects that a formula fixes at zero are listed with a message", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), x = 1:3, z = c(2, 5))
  found <- function(formula, contrast = "treatment", ..., scale = FALSE) bt_restrictions(bt_design(formula, d, contrast = contrast, scale = scale, ...))
  zero <- function(...) as.list(found(...)[c("term", "axis", "omitted", "type", "reference")])
  expect_identical(zero(~ f + f:x), list(term = "f:x", axis = "f", omitted = "x", type = "reference", reference = "a"))
  expect_identical(zero(~ 0 + f), list(term = "f", axis = "f", omitted = "intercept", type = "reference", reference = "a"))
  expect_identical(zero(~ f:h)[2:5], list(axis = c("f", "h"), omitted = c("h", "f"), type = rep("reference", 2L), reference = c("a", "u")))
  for (formula in list(~ f * x, ~ f * h * x, ~ x:f + x, ~ x, ~ 1, ~ x:z)) for (contrast in c("treatment", "meandif")) {
    expect_length(zero(formula, contrast)$term, 0L)
  }
  expect_identical(zero(~ f + f:x, "meandif"), list(term = "f:x", axis = "f", omitted = "x", type = "average", reference = NA_character_))
  expect_length(zero(~ f + f:x, "independent")$term, 0L)
  expect_length(zero(~ f + f:x, formula_parsing = "R")$term, 0L)
  # The listed slope is zero: the design has none for the first level.
  design <- bt_design(~ f + f:x, d, contrast = "treatment")
  expect_true(all(design$matrix[d$f == "a", design$terms == "f:x"] == 0))
  # Independent levels contain the lower-order term.
  expect_identical(zero(~ 0 + f + f:x, formula_parsing = "R"), zero(~ x))
  # A centered predictor fixes the other one at its mean, an uncentered one does not.
  expect_identical(zero(~ x:z, scale = TRUE)[c("axis", "omitted", "type")], list(axis = c("x", "z"), omitted = c("z", "x"), type = rep("mean", 2L)))
  expect_identical(zero(~ x:z, scale = list(x = TRUE, z = FALSE))$axis, "x")
  expect_length(zero(~ x * z, scale = TRUE)$term, 0L)

  # The decided wording
  expect_identical(found(~ 0 + f, "meandif")$message, paste(
    "The formula has no intercept and f has meandif contrasts, so the average of its levels is fixed at zero.",
    "If you wish to estimate an independent intercept for each level, specify independent contrasts for f."))
  expect_identical(found(~ f + f:x)$message, paste(
    "The slope of x is fixed at zero in the reference level a of f, so the model depends on the reference level.",
    "If you wish to estimate an independent slope of x for each level, specify independent contrasts for f or formula_parsing = \"R\"."))
  standardize <- "standardize_continuous_predictors = FALSE"
  expect_identical(unique(bt_restrictions(bt_design(~ x:z, d), uncentered = standardize)$message), paste(
    "The formula has x:z without z and x, and x and z are centered. The effect of z is fixed at zero at the mean of x. The effect of x is fixed at zero at the mean of z.",
    "If you wish to fix them at x = 0 and z = 0, as in lm() with unscaled predictors, specify standardize_continuous_predictors = FALSE.",
    "The intercept and its prior then also refer to x = 0 and z = 0."))
  expect_identical(bt_restrictions(bt_design(~ 0 + x, d), uncentered = standardize)$message, paste(
    "The formula has no intercept, and x is centered. The intercept is therefore fixed at zero at the mean of x.",
    "If you wish to fix it at x = 0, as in lm() with unscaled predictors, specify standardize_continuous_predictors = FALSE."))
  random <- bt_design(~ x, d, random = TRUE)
  expect_length(bt_restrictions(random, group = "g")$term, 0L)
  expect_identical(bt_restrictions(random, group = "g", correlated = FALSE, uncentered = standardize)$message, paste(
    "The intercept and the slope of x are uncorrelated in g, and x is centered. They are therefore uncorrelated at the mean of x.",
    "If you wish them to be uncorrelated at x = 0, as in lme4 with unscaled predictors, specify standardize_continuous_predictors = FALSE.",
    "The intercept and its prior then also refer to x = 0."))

  # A term of the same group can have the effect that another one leaves out.
  slope <- bt_design(~ 0 + x, d, random = TRUE)
  expect_match(bt_restrictions(slope, group = "g")$message, "has no intercept")
  expect_identical(bt_restrictions(slope, group = "g", uncentered = standardize, others = list(bt_design(~ 1, d, random = TRUE)))$message,
                   bt_restrictions(random, group = "g", correlated = FALSE, uncentered = standardize)$message)
  levels <- bt_design(~ 0 + f, d, contrast = "meandif", random = TRUE)
  expect_match(bt_restrictions(levels, group = "g")$message, "has no intercept")
  expect_length(bt_restrictions(levels, group = "g", others = list(bt_design(~ 1, d, random = TRUE)))$term, 0L)
  # Without an intercept there is nothing to say about it.
  expect_no_match(bt_restrictions(bt_design(~ 0 + x:f, d))$message, "its prior")
  # R parsing is named only where it gives the factor indicators.
  expect_match(found(~ 0 + h, "treatment")$message, "formula_parsing")
  expect_no_match(found(~ 0 + f + h, c(f = "meandif", h = "treatment"))$message, "formula_parsing")
  expect_no_match(found(~ 0 + f + h, c(f = "meandif", h = "treatment"), formula_parsing = "R")$message, "formula_parsing")
})

test_that("designs of effects that add up share a basis in original units if a shift needs it", {
  set.seed(1)
  data <- data.frame(x = rnorm(24, 3), z = rnorm(24, -1), f = factor(rep(c("a", "b", "c"), 8)))
  block <- function(formula, ...) bt_design(formula, data, random = TRUE, scale = TRUE, ...)
  check <- function(designs, expected, ids = NULL) {
    out <- bt_original_designs(designs, data)
    expect_identical(lapply(out, `[[`, "blocks"), expected)
    for (own in out) {
      fitted <- do.call(cbind, lapply(designs[own$blocks], `[[`, "matrix"))
      expect_equal(unname(own$design$matrix %*% own$basis), unname(fitted))
      expect_equal(own$design$columns, bt_original_design(own$design, data)$design$columns)
    }
    if (!is.null(ids)) expect_setequal(unique(out[[1L]]$design$terms), ids)
    invisible(out)
  }
  # The same coefficients as in one term
  apart <- check(list(block(~ 1), block(~ 0 + x)), list(1:2), c("intercept", "x"))
  one <- bt_original_design(block(~ x), data)
  expect_equal(unname(apart[[1L]]$basis), unname(one$basis))
  check(list(block(~ 1), block(~ 0 + f, contrast = "independent")), list(1L, 2L))
  # A term that has all it needs keeps its own coefficients.
  check(list(block(~ 1), block(~ x)), list(1L, 2L))
  check(list(block(~ 1), block(~ 0 + f:x, contrast = "independent")), list(1:2))
  check(list(block(~ 0 + f, contrast = "meandif"), block(~ 0 + f:x, contrast = "meandif"), block(~ 1)), list(1:2, 3L), c("f", "f:x"))
  check(list(block(~ 0 + x:z), block(~ 1), block(~ 0 + f, contrast = "meandif")), list(1:2, 3L), c("intercept", "x", "z", "x:z"))
  expect_error(bt_original_designs(block(~ x), data), class = "BayesTools_design_error")
  other <- bt_design(~ 0 + x, data, random = TRUE, scale = FALSE)
  expect_length(bt_original_designs(list(block(~ 1), other), data), 2L)
  expect_error(bt_original_designs(list(block(~ x), bt_design(~ 0 + x:z, data, random = TRUE, scale = c(x = FALSE, z = TRUE))), data),
               class = "BayesTools_design_basis_unavailable")
})

test_that("the prior of a main effect sets the contrast of its factor", {
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")
  joint <- prior_factor("mnormal", list(0, 1), contrast = "orthonormal")
  zero <- prior_factor("point", list(0), contrast = "independent")
  own <- function(contrast, ...) bt_factor_contrasts(c("f", "h"), contrast, list(...))
  expect_identical(own("meandif"), c(f = "meandif", h = "meandif"))
  expect_identical(own("meandif", list(f = treatment, `f:h` = joint)), c(f = "treatment", h = "meandif"))
  expect_identical(own("meandif", list(f = prior("normal", list(0, 1))), list(f = zero)), c(f = "meandif", h = "meandif"))
  expect_identical(own("meandif", list(f = joint), list(f = zero)), c(f = "orthonormal", h = "meandif"))
  expect_identical(own(c(h = "independent"), list(f = joint)), c(f = "orthonormal", h = "independent"))
  expect_identical(own("meandif", list(f = prior_ordered(prior("normal", list(0, 1)))))[["f"]], "cumulative")
  expect_error(own("meandif", list(f = joint), list(f = treatment)), "orthonormal and treatment", class = "BayesTools_contrast_conflict")
  expect_error(own(c(f = "meandif", h = "meandif"), list(f = joint)), "stated contrast is meandif", class = "BayesTools_contrast_conflict")
  expect_error(own(c(f = "meandif")), "State the contrast of h", class = "BayesTools_design_error")
  expect_error(own("sum"), class = "BayesTools_design_error")
})

test_that("the added terms of original units name their sources", {
  data <- data.frame(x = c(1, 4, 2, 7, 3, 9), z = c(2, 5, 3, 7, 1, 4), f = factor(rep(c("a", "b", "c"), 2)))
  added <- function(formula, ..., rows = data) {
    design <- bt_design(formula, rows, ...)
    bt_added_terms(bt_original_design(design, rows), design)
  }
  own <- added(~ x:z)
  expect_setequal(own$added, c("x", "z"))
  expect_identical(own$sources, "x:z")
  expect_match(own$note, "leaves out x and z. In original units they follow from x:z, because x and z were centered for the fit. The tests of x, z and x:z are the same test.", fixed = TRUE)
  # a sum of two coefficients has a test of its own
  expect_no_match(added(~ x:z + x:f)$note, "same test")
  expect_match(added(~ f:x)$note, "The tests of f and f:x are the same test", fixed = TRUE)
  expect_match(added(~ 0 + x)$note, "leaves out the intercept. In original units it follows from x, because x was centered", fixed = TRUE)
  expect_null(added(~ x * z))
  expect_null(added(~ x:z, center = FALSE))
  # predictors that are centered in the data
  rows <- transform(data, x = x - mean(x), z = z - mean(z))
  expect_null(added(~ x:z, rows = rows))
  expect_identical(unname(bt_design(~ x, rows)$center), 0)
})

test_that("a predictor with the mean zero up to rounding has the same original units", {
  data <- data.frame(x = seq(-1, 1, length.out = 12L))
  for (weights in list(NULL, rep(1, 12L))) {
    design <- bt_design(~ x, data, prefix = "mu", weights = weights)
    expect_identical(unname(design$means), 0)
    expect_identical(unname(bt_original_design(design, data)$basis[1L, 2L]), 0)
  }
})
