test_that("R parsing preserves indicator and contrast columns within a written formula", {
  d <- expand.grid(g = factor(letters[1:3]), h = factor(LETTERS[1:2]), x = 1:3)
  formulas <- list(~0+g, ~0+h+g, ~0+g+h, ~g+g:x, ~g/x, ~g+g:h, ~g+g:h+g:x,
                   ~g:h, ~0+g:h, ~0+g*x, ~h:g+g+x, ~g*x*h)
  for (formula in formulas) {
    fitted <- bt_design(formula, d, contrast = "treatment", formula_parsing = "R")
    reference <- stats::model.matrix(formula, transform(d, x = as.numeric(scale(x))))
    expect_identical(fitted$raw_column_names, colnames(reference))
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

test_that("R logical axes distinguish fixed and random predictor rules", {
  d <- data.frame(flag = rep(c(TRUE,FALSE), 3L), g = factor(rep(letters[1:3],2L)))
  fixed <- bt_design(~0+flag+g, d, contrast = "treatment", formula_parsing = "R")
  random <- bt_design(~0+flag+g, d, contrast = "treatment", formula_parsing = "R", random = TRUE)
  expect_identical(fixed$raw_column_names, c("flag","ga","gb","gc"))
  expect_identical(random$raw_column_names, c("flagTRUE","gb","gc"))
  expect_equal(as.numeric(fixed$matrix[,1L]), as.numeric(scale(d$flag)))
  expect_error(bt_design(~0+flag+g, d, contrast = "treatment", formula_parsing = "R", scale = FALSE),
               class = "BayesTools_formula_logical_indicator")
})
