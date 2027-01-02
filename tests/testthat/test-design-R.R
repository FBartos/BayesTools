test_that("R parsing preserves indicator and contrast columns within a written formula", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:3)
  formulas <- list(~0+g, ~0+h+g, ~0+g+h, ~g+g:x, ~g/x, ~g+g:h, ~g+g:h+g:x,
                   ~g:h, ~0+g:h, ~0+g*x, ~h:g+g+x, ~g*x*h)
  for (formula in formulas) {
    fitted <- bt_design(formula, d, contrast = "treatment", formula_parsing = "R")
    reference <- stats::model.matrix(formula, transform(d, x = as.numeric(scale(x))))
    expect_equal(as.numeric(fitted$matrix), as.numeric(reference), tolerance = 1e-8)
    held <- d[c(3L, 7L, 12L), ]
    expect_equal(bt_design_at(fitted, held), fitted$matrix[c(3L, 7L, 12L), , drop = FALSE])
  }
  fitted <- bt_design(~g+g:x, d, contrast = "treatment", formula_parsing = "R")
  expect_equal(sum(fitted$terms == "g:x"), 3)
  expect_equal(fitted$term_contrast$g, c(g = "treatment"))
  expect_equal(fitted$term_contrast[["g:x"]], c(g = "independent"))
  average <- bt_design_at(fitted, d, average = "g")
  expect_equal(unname(average[1L, 2:3]), rep(1/3, 2L))
  expect_equal(unname(average[1L, 4:6]), rep(as.numeric(scale(d$x))[1L]/3, 3L))
  declared <- bt_design(~g+g:x, d, contrast = "treatment")
  expect_equal(sum(declared$terms == "g:x"), 2)
  expect_equal(unname(declared$matrix[d$g == "a", -1L]), matrix(0, 6, 4))
})

test_that("a lower-order centering shift is represented on its own categorical basis", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:3)
  held <- d[c(1L, 3L, 5L), ]
  held$x <- c(-2, .5, 6)
  for (formula in list(~0+g*x, ~g+g:x, ~g+g:h+g:x)) {
    scaled <- bt_design(formula, d, contrast = "treatment", formula_parsing = "R")
    raw <- bt_design(formula, d, contrast = "treatment", formula_parsing = "R", scale = FALSE)
    expect_equal(bt_design_at(raw, held) %*% bt_basis(scaled), bt_design_at(scaled, held), tolerance = 1e-8)
  }
  unresolved <- bt_design(~g:x, d, contrast = "treatment", formula_parsing = "R")
  expect_error(bt_basis(unresolved), class = "BayesTools_design_basis_unavailable")
  expect_error(bt_design(~g, d, formula_parsing = "automatic"), class = "BayesTools_design_input")
})

test_that("R parsing changes treatment factors only", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), x = 1:4)
  for (contrast in c("meandif", "orthonormal", "independent", "cumulative")) {
    for (formula in list(~ 0 + f, ~ f:x, ~ f + f:h, ~ h + f:h, ~ f * h * x, ~ 0 + x + f:x)) for (random in c(TRUE, FALSE)) {
      R <- bt_design(formula, d, contrast = contrast, formula_parsing = "R", random = random)
      declared <- bt_design(formula, d, contrast = contrast, random = random)
      expect_identical(R$matrix, declared$matrix)
      expect_identical(R$term_contrast, declared$term_contrast)
      expect_length(unlist(R$promoted), 0L)
    }
  }
  # The expansion of an enforced factor does not pass to a treatment factor.
  mixed <- function(formula, contrast) bt_design(formula, d, contrast = contrast, formula_parsing = "R")
  own <- mixed(~ 0 + f + h, c(f = "meandif", h = "treatment"))
  expect_identical(own$ids, c("mu_f[1]", "mu_f[2]", "mu_h"))
  expect_identical(own$term_contrast$h, c(h = "treatment"))
  # 1 + h + f:h has the effect of f in every level of a treatment factor h
  for (contrast in c("meandif", "independent")) {
    own <- mixed(~ h + f:h, c(f = contrast, h = "treatment"))
    expect_identical(own$term_contrast[["h:f"]], c(h = "independent", f = contrast)[names(own$term_contrast[["h:f"]])])
    expect_identical(sum(own$terms == "h:f"), if (contrast == "meandif") 4L else 6L)
  }
})

test_that("logical predictors are factors with both levels", {
  d <- data.frame(flag = rep(c(TRUE, FALSE), 3L), g = factor(rep(letters[1:3], 2L)), x = 1:6)
  as_factor <- transform(d, flag = factor(flag, c(FALSE, TRUE)))
  for (formula in list(~ flag, ~ 0 + flag + g, ~ flag * x, ~ flag:x)) for (parsing in c("declared", "R")) for (random in c(TRUE, FALSE)) {
    for (contrast in c("treatment", "meandif")) for (scale in c(TRUE, FALSE)) {
      build <- function(data) bt_design(formula, data, contrast = contrast, formula_parsing = parsing, random = random, scale = scale)
      own <- build(d)
      expect_identical(own$matrix, build(as_factor)$matrix)
      expect_identical(own$levels$flag, c("FALSE", "TRUE"))
      expect_identical(bt_design_at(own, d[2:3, ]), own$matrix[2:3, , drop = FALSE])
    }
  }
  # also if only one value occurs
  expect_identical(bt_design(~ x + flag, d[d$flag, ], contrast = "treatment")$levels$flag, c("FALSE", "TRUE"))
})

test_that("each predictor can be centered and scaled on its own", {
  set.seed(1)
  d <- data.frame(x = stats::rnorm(20, 3), z = stats::rnorm(20, -2, 4), f = gl(4, 5, labels = letters[1:4]))
  for (parsing in c("declared", "R")) for (formula in list(~ x * z, ~ x:z, ~ f:x + z, ~ log(x) + x:z:f)) {
    axes <- names(bt_design(formula, d)$numeric)
    for (scaled in axes) for (centered in axes) {
      flag <- function(own) stats::setNames(as.list(axes == own), axes)
      design <- bt_design(formula, d, scale = flag(scaled), center = flag(centered), contrast = "treatment", formula_parsing = parsing)
      expect_identical(names(which(design$scale != 1)), scaled)
      expect_identical(names(which(design$center != 0)), centered)
      expect_equal(design$center[[centered]], design$means[[centered]])
      expect_equal(unname(bt_design_at(design, d[c(2, 9), ])), unname(design$matrix[c(2, 9), , drop = FALSE]))
      out <- bt_original_design(design, d)
      expect_equal(unname(out$design$matrix %*% out$basis), unname(design$matrix), tolerance = 1e-10)
      # Only the lower-order terms of the centered predictor are added.
      if (identical(formula, ~ x:z)) expect_setequal(out$design$terms, c("intercept", setdiff(axes, centered), "x:z"))
    }
  }
  expect_identical(bt_design(~ x + z, d, scale = c(z = FALSE, x = TRUE))$scale[["z"]], 1)
  expect_identical(bt_design(~ x + z, d, scale = list(x = FALSE, z = TRUE))$center[["x"]], 0)
  for (wrong in list(list(x = TRUE), list(x = TRUE, z = FALSE, f = TRUE), c(x = TRUE, x = FALSE), list(TRUE, FALSE), list(x = TRUE, z = NA), list(x = 1, z = 2))) {
    expect_error(bt_design(~ x + z + f, d, scale = wrong), "'scale'|scale", class = "BayesTools_design_input")
  }
})

test_that("the columns of a design can be centered", {
  set.seed(1)
  data <- data.frame(x = stats::rnorm(40, 5), z = stats::runif(40), f = gl(4, 10, labels = letters[1:4]))
  data$y <- stats::rnorm(40)
  new <- data[c(3, 14, 38), ]
  for (parsing in c("R", "declared")) for (scale in c(FALSE, TRUE)) {
    design <- bt_design(~ x * f + s(z), data, scale = scale, contrast = "treatment", formula_parsing = parsing, center = "columns")
    raw    <- bt_design(~ x * f + s(z), data, scale = FALSE, contrast = "treatment", formula_parsing = parsing)
    expect_equal(unname(colMeans(design$matrix)), c(1, rep(0, ncol(design$matrix) - 1L)))
    b <- stats::rnorm(ncol(design$matrix))
    expect_equal(drop(design$matrix %*% b), drop(raw$matrix %*% bt_basis(design) %*% b))
    # The intercept is the linear predictor at the means of the columns.
    expect_equal(b[1L], drop(colMeans(raw$matrix) %*% bt_basis(design) %*% b))
    expect_equal(drop(bt_design_at(design, new) %*% b), drop(design$matrix %*% b)[c(3, 14, 38)], ignore_attr = TRUE)
    original <- bt_original_design(design, data)
    expect_equal(original$design$matrix %*% original$basis, design$matrix, ignore_attr = TRUE)
  }
  weights <- rep(1:2, 20)
  weighted <- bt_design(~ x + f, data, scale = FALSE, center = "columns", weights = weights)
  expect_equal(unname(drop(weights %*% weighted$matrix)[-1L]), rep(0, 4))
  expect_error(bt_design(~ 0 + f, data, formula_parsing = "R", contrast = "treatment", center = "columns"), "needs an intercept", class = "BayesTools_design_error")
  expect_error(bt_design(~ x, data, center = "column"), "'center' must be", class = "BayesTools_design_error")
})

test_that("every formula with mixed contrasts converts to original units", {
  set.seed(1)
  data <- data.frame(f = factor(sample(c("a", "b", "c"), 60, TRUE)), h = factor(sample(c("u", "v"), 60, TRUE)), x = rnorm(60, 3, 2), z = rnorm(60, -1))
  formulas <- list(~ 0 + f + h + x:h, ~ f:h + h:x + x:f, ~ 0 + x:f + h, ~ 1 + f:x:h, ~ 0 + f + h:x, ~ x + f:h, ~ x:z + f:x, ~ 0 + h + f:x:z)
  contrasts <- expand.grid(f = c("meandif", "orthonormal", "treatment", "independent"), h = c("meandif", "treatment", "independent"), stringsAsFactors = FALSE)
  for (formula in formulas) for (i in seq_len(nrow(contrasts))) for (random in c(FALSE, TRUE)) {
    contrast <- unlist(contrasts[i, ])
    design <- bt_design(formula, data, contrast = contrast[intersect(names(contrast), all.vars(formula))], formula_parsing = "R", scale = TRUE, random = random)
    original <- bt_original_design(design, data)
    expect_equal(unname(original$design$matrix %*% original$basis), unname(design$matrix), tolerance = 1e-8, label = deparse1(formula))
  }
})
