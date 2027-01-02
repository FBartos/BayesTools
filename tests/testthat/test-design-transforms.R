transform_data <- function(n = 40L) {
  set.seed(1)
  data.frame(x = stats::rexp(n) + .1, z = stats::rnorm(n, 3), t = seq_len(n), k = rep_len(c(4, 6, 8, 6), n),
             f = factor(rep_len(c("a", "b", "c"), n)), flag = rep_len(c(TRUE, FALSE, FALSE), n))
}

transform_formulas <- list(
  ~ log(x), ~ sqrt(x) + I(x^2), ~ exp(-x), ~ x * I(x^2), ~ I(x * z), ~ I(flag * x), ~ I(x - mean(x)),
  ~ scale(x) + I(scale(z)^2), ~ poly(x, 2), ~ 0 + poly(x, 2), ~ poly(x, 3) * z, ~ poly(x, 2):f, ~ z + f * log(x),
  ~ poly(x, z, degree = 2), ~ poly(log(x), 2, raw = TRUE), ~ sin(2 * pi * t / 12) + cos(2 * pi * t / 12),
  ~ pmax(x - 1, 0) + x, ~ factor(k) * z, ~ factor(k, labels = c("low", "mid", "high")),
  ~ cut(x, c(0, .5, 1, Inf)), ~ cut(x, quantile(x, c(0, .5, 1)), include.lowest = TRUE), ~ (x > 1) * z,
  ~ I(f == "a") + z, ~ ifelse(x > 1, "hi", "lo"), ~ . + log(x), ~ poly(degree = 2, x = x), ~ I(x^2L) + poly(z, 2L),
  ~ cut(x, breaks = c(0L, 1L, 10L)), ~ . - z + log(x), ~ poly(x, 2, raw = T), ~ factor(labels = c("low", "mid", "high"), x = k),
  ~ ns(x, 3) * f, ~ bs(x, 5) + z, ~ ns(log(x), df = 1), ~ bs(x, knots = c(.5, 1), degree = 2, Boundary.knots = c(0, 9)), ~ 0 + ns(z, 4, intercept = TRUE))
# The environment of these formulas
ns <- splines::ns
bs <- splines::bs

test_that("transformed predictors have the columns of a model matrix", {
  d <- transform_data()
  for (formula in transform_formulas) {
    design <- bt_design(formula, d, scale = FALSE, contrast = "treatment", formula_parsing = "R")
    reference <- stats::model.matrix(stats::terms(formula, data = d), d)
    expect_equal(unname(design$matrix), matrix(reference, nrow(d)), tolerance = 1e-12, label = format(formula))
  }
})

test_that("new rows use the transformation of the training data", {
  d <- transform_data()
  new <- d[c(3L, 9L, 7L), ]
  new$x <- c(.5, .2, 1)
  for (formula in transform_formulas) for (parsing in c("declared", "R")) for (weights in list(NULL, rep(1:2, 20L))) for (center in c(TRUE, FALSE)) {
    label <- paste(format(formula), parsing)
    design <- bt_design(formula, d, contrast = "treatment", formula_parsing = parsing, weights = weights, center = center)
    expect_equal(unname(bt_design_at(design, d)), unname(design$matrix), tolerance = 1e-10, label = label)
    each <- do.call(rbind, lapply(1:3, function(i) bt_design_at(design, new[i, ])))
    expect_equal(unname(bt_design_at(design, new)), unname(each), tolerance = 1e-10, label = label)
    original <- bt_original_design(design, d)
    expect_equal(unname(bt_design_at(original$design, new) %*% original$basis), unname(each), tolerance = 1e-9, label = label)
    for (term in unique(design$terms)) expect_true(all(is.finite(bt_design_at(design, bt_grid(design, term)))), label = label)
  }
  # As for predictions of lm()
  fit <- stats::lm(z ~ poly(x, 2) * f + log(x), d)
  design <- bt_design(~ poly(x, 2) * f + log(x), d, scale = FALSE, contrast = "treatment", formula_parsing = "R")
  expect_equal(drop(unname(bt_design_at(design, new) %*% stats::coef(fit))), unname(stats::predict(fit, new)), tolerance = 1e-8)
  # also beyond the training data, where a natural spline is linear
  fit <- stats::lm(z ~ ns(x, 3) + bs(t, 4), d)
  design <- bt_design(~ ns(x, 3) + bs(t, 4), d, scale = FALSE)
  new$x[1L] <- 2 * max(d$x)
  expect_equal(drop(unname(bt_design_at(design, new) %*% stats::coef(fit))), unname(stats::predict(fit, new)), tolerance = 1e-8)
  expect_identical(design$terms, rep(c("intercept", "ns(x, 3)", "bs(t, 4)"), c(1, 3, 4)))
  expect_identical(design$numeric[[1L]], paste0("ns(x, 3)[", 1:3, "]"))
})

test_that("each column of a transformed predictor is standardized", {
  d <- transform_data()
  design <- bt_design(~ poly(x, 2) + log(x), d)
  expect_equal(unname(colMeans(design$matrix)), c(1, 0, 0, 0), tolerance = 1e-12)
  expect_equal(unname(apply(design$matrix[, -1L], 2L, stats::sd)), c(1, 1, 1), tolerance = 1e-12)
  expect_identical(design$terms, c("intercept", "poly(x, 2)", "poly(x, 2)", "log(x)"))
  expect_identical(design$numeric, list("poly(x, 2)" = c("poly(x, 2)[1]", "poly(x, 2)[2]"), "log(x)" = "log(x)"))
  expect_equal(design$means[["log(x)"]], mean(log(d$x)))
  # An orthogonal polynomial does not shift the intercept.
  expect_identical(unname(bt_basis(design)[1L, 2:3]), c(0, 0))
  restored <- unserialize(serialize(design, NULL))
  expect_identical(bt_design_at(restored, d[2:3, ]), bt_design_at(design, d[2:3, ]))
})

test_that("terms record the data columns that they come from", {
  d <- transform_data()
  design <- bt_design(~ poly(x, 2) * log(z) + factor(k) + I(x * z):f, d)
  expect_identical(design$sources, list(intercept = character(), "poly(x, 2)" = "x", "log(z)" = "z", "factor(k)" = "k",
    "poly(x, 2):log(z)" = c("x", "z"), "I(x * z):f" = c("x", "z", "f")))
  expect_identical(design$inputs, c("x", "z", "k", "f"))
  axes <- bt_formula_axes(~ poly(x, 2) + factor(k) + z + f, d)
  expect_identical(lapply(axes, `[[`, "sources"), list("poly(x, 2)" = "x", "factor(k)" = "k", z = "z", f = "f"))
  expect_identical(vapply(axes, `[[`, NA, "categorical", USE.NAMES = FALSE), c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(vapply(axes, `[[`, 1L, "columns", USE.NAMES = FALSE), c(2L, 3L, 1L, 3L))
  expect_identical(bt_formula_axes(~ log(x + z))[["log(x + z)"]]$sources, c("x", "z"))
  expect_identical(bt_match_terms(c("poly(x,2)", "z:I(x^ 2)", "q"), c("I(x^2):z", "poly(x, 2)")), c("poly(x, 2)", "I(x^2):z", "q"))
})

test_that("a factor of several columns takes them from observed rows", {
  d <- data.frame(age = rep(c(32, 48, 64), 4), onset = rep(c(30, 40, 45), 4), g = rep(c("a", "b"), 6))
  term <- "cut(age - onset, c(0, 5, 10, 50))"
  design <- bt_design(~ cut(age - onset, c(0, 5, 10, 50)) * g, d)
  grid <- bt_grid(design, term)
  expect_equal(grid[c("age", "onset")], d[1:3, c("age", "onset")])
  expect_identical(names(grid), design$inputs)
  X <- bt_design_at(design, bt_grid(design, paste0(term, ":g")))
  expect_identical(nrow(unique(X)), 6L)
  # No onset of the data gives age 32 the other levels of the first factor.
  for (formula in list(~ cut(age - onset, c(0, 5, 10, 50)):factor(age), ~ cut(age - onset, c(0, 5, 10, 50)):age)) {
    shared <- bt_design(formula, d)
    expect_error(bt_grid(shared, shared$terms[2L]), "every combination", class = "BayesTools_design_input")
  }
})

test_that("factors that share columns take every combination of their levels from the data", {
  d <- expand.grid(age = c(44, 42), onset = c(32, 40), g = c("a", "b"), z = c(1, 5), u = c(0, 3))
  design <- bt_design(~ cut(age - onset, c(0, 5, 15)) * factor(age) * g, d)
  grid <- bt_grid(design, "cut(age - onset, c(0, 5, 15)):factor(age)")
  expect_equal(grid[c("age", "onset")], data.frame(age = c(42, 42, 44, 44), onset = c(40, 32, 40, 32)))
  X <- bt_design_at(design, bt_grid(design, "cut(age - onset, c(0, 5, 15)):factor(age):g"))
  expect_identical(c(nrow(unique(X)), qr(X)$rank), c(8L, 8L))
  # Factors that share no column are crossed, also if a third one connects them.
  linked <- bt_design(~ cut(age - onset, c(0, 5, 15)):cut(z - u, c(-5, 0, 5)) + factor(onset + z), d)
  expect_identical(nrow(unique(bt_grid(linked, "cut(age - onset, c(0, 5, 15)):cut(z - u, c(-5, 0, 5))"))), 4L)
  restored <- unserialize(serialize(design, NULL))
  expect_identical(bt_grid(restored, "cut(age - onset, c(0, 5, 15)):factor(age)"), grid)

  # Values that were not observed together complete the combinations.
  d <- data.frame(x = c(1, 1, 2, 3, 3, 1), z = c(0, 2, 5, 4, 2, 5))
  design <- bt_design(~ factor(x > z) * factor(x), d, scale = FALSE)
  grid <- bt_grid(design, "factor(x > z):factor(x)")
  expect_equal(grid$x, c(1, 1, 2, 2, 3, 3))
  expect_identical(grid$x > grid$z, rep(c(FALSE, TRUE), 3))
  # Settings without a value of the function are left out.
  d <- data.frame(age = rep(c(46, 42, 42, 44), 6), onset = rep(c(43, 35, 41, 35), 6))
  design <- bt_design(~ I(log(age - onset) > 1.5) * factor(age), d)
  expect_identical(qr(bt_design_at(design, bt_grid(design, utils::tail(design$terms, 1L))))$rank, 6L)
  # So is a level without data, unless the settings give it in every combination.
  d <- data.frame(x = rep(c(2, 9, 3, 7), 6), z = rep(c(1, 8, 4, 9), 6))
  design <- bt_design(~ cut((x + z) / 2, c(0, 4, 5, 10)) * factor(z > x), d)
  grid <- bt_grid(design, utils::tail(design$terms, 1L))
  expect_identical(as.integer(cut((grid$x + grid$z) / 2, c(0, 4, 5, 10))), rep(1:3, 2))
  expect_identical(grid$z > grid$x, rep(c(FALSE, TRUE), each = 3))
  # They give the band from 5 to 6 only with z above x, and the last one never.
  design <- bt_design(~ cut((x + z) / 2, c(0, 4, 5, 6, 10, 90)) * factor(z > x), d)
  grid <- bt_grid(design, utils::tail(design$terms, 1L))
  expect_identical(as.integer(cut((grid$x + grid$z) / 2, c(0, 4, 5, 6, 10, 90))), rep(c(1L, 2L, 4L), 2))
  expect_identical(qr(bt_design_at(design, grid))$rank, 6L)
  # A level without data of either factor lacks combinations. Only the one with fewer is left out.
  d <- data.frame(a = c(8, 3, 3, 9, 7, 4), b = c(6, 4, 9, 6, 0, 5), z = c(1, 5, 10, 5, 6, 9))
  design <- bt_design(~ cut(a + b, c(-1, 5, 10, 15, 20)) * cut(b + z, c(-1, 5, 10, 15, 20)), d)
  expect_identical(nrow(bt_grid(design, utils::tail(design$terms, 1L))), 9L)
})

test_that("complete combinations of the data need no other settings", {
  # The other settings would change the type of the function or be too many.
  d <- data.frame(age = rep(c(32, 48, 64), 4), onset = rep(c(30, 40, 45), 4))
  design <- bt_design(~ factor(ifelse(age >= onset, age - onset, "unknown")), d)
  expect_equal(bt_grid(design, design$terms[2L]), d[1:3, ], ignore_attr = "row.names")
  set.seed(1)
  items <- as.data.frame(matrix(sample(1:10, 1700, TRUE), 100))
  score <- paste0("cut((", paste(names(items), collapse = " + "), ") / 17, c(0, 5, 5.5, 6, 10))")
  design <- bt_design(stats::as.formula(paste("~", score)), items)
  expect_identical(nrow(bt_grid(design, design$terms[2L])), 4L)
  # The levels from 0 to 3 have no data, and the items too many settings to look for them.
  design <- bt_design(stats::as.formula(paste("~", sub("c(0, 5,", "c(0, 1, 2, 3, 5,", score, fixed = TRUE))), items)
  expect_identical(nrow(bt_grid(design, design$terms[2L])), 4L)
  design <- bt_design(stats::as.formula(paste("~ V1 *", score)), items)
  expect_error(bt_grid(design, utils::tail(design$terms, 1L)), "combinations", class = "BayesTools_design_input")
})

test_that("new data have the number type of the training data", {
  d <- expand.grid(platelets = c(100000L, 200000L), dose = c(1, 4), rep = 1:6)
  for (type in c("integer", "double")) {
    storage.mode(d$platelets) <- type
    design <- bt_design(~ factor(platelets / dose > 90000) * factor(platelets), d)
    expect_identical(nrow(bt_grid(design, utils::tail(design$terms, 1L))), 4L)
    expect_identical(bt_design_at(design, data.frame(platelets = 100000, dose = 4)), bt_design_at(design, data.frame(platelets = 100000L, dose = 4)))
    expect_identical(design$levels[["factor(platelets)"]], as.character(sort(unique(d$platelets))))
    # in any rows
    new <- bt_design_levels(design, data.frame(platelets = c(100000.5, 100000), dose = 4))
    expect_identical(as.character(new[["factor(platelets)"]]), c(NA, as.character(d$platelets[1L])))
    # .Machine$integer.max is about 2.1e9.
    sizes <- data.frame(n1 = c(11, 25, 400, 150000), n2 = c(12, 20, 380, 120000))
    storage.mode(sizes$n1) <- storage.mode(sizes$n2) <- type
    design <- bt_design(~ sqrt((n1 + n2) / (n1 * n2)) + poly(n1, 2) + I(-n1), sizes[c(1:4, 1:4), ], scale = FALSE, center = FALSE)
    new <- data.frame(n1 = c(1e6, 20.5, 3e9), n2 = c(1e6, 30, 2e9))
    expected <- cbind(sqrt((new$n1 + new$n2) / (new$n1 * new$n2)), -new$n1)
    expect_equal(bt_design_at(design, new)[, c(2L, 5L)], expected, ignore_attr = TRUE)
    expect_identical(bt_design_at(design, new), do.call(rbind, lapply(1:3, function(i) bt_design_at(design, new[i, ]))))
  }
})

test_that("numbers next to text are written as in R", {
  numbers <- c(0, .0001, 100000, 200000)
  formulas <- c("factor(x)", "as.factor(x)", "factor(x, levels = c(200000, 100000, .0001, 0))", "factor(x, levels = c('0', '1e-04', '1e+05', '2e+05'))",
                "factor(x, labels = c('a', 'b', 'b', 'c'))", "factor(x, levels = c(0, .0001, 100000, 200000), labels = c('d', 'c', 'b', 'a'))",
                "factor(x == '1e+05')", "factor(x != other)", "ifelse(x == 0, 'control', x)", "ifelse(x != 0, x, 'control')",
                "factor(ifelse(x == 0, 'control', x), levels = c('control', .0001, 100000, 200000))", "factor(arm, levels = c('control', .0001, 100000, 200000))",
                "factor(arm, levels = c('control', '1e-04', '1e+05', '2e+05'))", "factor(ifelse(text == '0', 'control', text), labels = c('high', 'high', 'low', 'control'))",
                "ifelse(x > 1, text, x)", "factor(ifelse(x > 1, 'high', ifelse(x > 0, x, 'none')))")
  check <- function(d, formulas) {
    for (parsing in c("declared", "R")) for (formula in formulas) {
      expected <- eval(str2lang(formula), d)
      # factor() matches the numbers of an integer column since R 4.5.
      if (anyNA(expected)) next
      design <- bt_design(stats::as.formula(paste("~", formula)), d, contrast = "treatment", formula_parsing = parsing)
      expect_identical(design$levels[[1L]], levels(factor(expected)), label = formula)
      # with other options than in training, together and alone
      old <- options(scipen = 999, OutDec = ",")
      tryCatch({
        together <- bt_design_levels(design, d)[[1L]]
        alone <- vapply(seq_len(nrow(d)), function(i) as.character(bt_design_levels(design, d[i, ])[[1L]]), "")
        original <- bt_original_design(design, d)
        expect_identical(getOption("OutDec"), ",")
      }, finally = options(old))
      expect_equal(unname(original$design$matrix %*% original$basis), unname(design$matrix), label = formula)
      expect_identical(as.character(together), as.character(expected), label = formula)
      expect_identical(alone, as.character(expected), label = formula)
    }
  }
  old <- options(scipen = 0, OutDec = ".")
  tryCatch({
    d <- data.frame(x = rep(numbers, 3))
    d$text <- as.character(d$x)
    d$other <- factor(d$text[c(1, 3, 2, 4)])
    d$arm <- ifelse(d$x == 0, "control", d$x)
    check(d, formulas)
    d <- data.frame(x = rep(c(50000L, 100000L, 200000L), 4))
    d$text <- as.character(d$x)
    d$other <- factor(rep(c("50000", "200000", "100000"), 4))
    check(d, c("factor(x)", "factor(x, levels = c(200000, 100000, 50000))", "factor(x, levels = c('200000', '100000', '50000'))", "factor(x == '100000')", "factor(x == other)",
               "ifelse(x == 50000, 'control', x)", "factor(ifelse(x > 100000, x, 0L))", "factor(ifelse(x > 100000, x, 0))"))
    # A repeated level is an error, as in R.
    expect_error(bt_design(~ factor(x, levels = c(50000, 100000, 200000, 200000)), d), "duplicated", class = "BayesTools_design_error")
    # A branch that no row selects is not evaluated.
    d <- data.frame(active = c(FALSE, TRUE, TRUE, TRUE), dose = 1:4)
    design <- bt_design(~ ifelse(active, ifelse(dose > 0, dose, "unknown"), 0), d, scale = FALSE, center = FALSE)
    expect_identical(bt_design_at(design, data.frame(active = FALSE, dose = 0))[[2L]], 0)
  }, finally = options(old))
})

test_that("the text of a number does not depend on the other rows", {
  each <- function(design, new) {
    together <- as.character(bt_design_levels(design, new)[[1L]])
    expect_identical(together, vapply(seq_len(nrow(new)), function(i) as.character(bt_design_levels(design, new[i, , drop = FALSE])[[1L]]), ""))
    together
  }
  d <- expand.grid(age = c(10L, 30L, 40L), dose = c(50000L, 100000L, 200000L), rep = 1:2)
  for (parsing in c("declared", "R")) {
    # Fractions in two integer columns
    design <- bt_design(~ ifelse(age < 18, "child", ifelse(dose < 75000, "low", dose)), d, formula_parsing = parsing)
    expect_identical(each(design, data.frame(age = c(30.5, 40, 30), dose = c(100000, 60000.5, 200000))), c("100000", "low", "200000"))
    # A branch with a double that no training row selects
    design <- bt_design(~ factor(ifelse(age == 0, 50000, dose)), d, formula_parsing = parsing)
    expect_identical(each(design, data.frame(age = c(10, 0), dose = 100000)), c("100000", "50000"))
  }
  design <- bt_design(~ I(age + dose) + I(age - dose) + ifelse(age > 20, age, 0L), d, scale = FALSE, center = FALSE)
  new <- data.frame(age = c(2e9, -2e9, 30.25), dose = c(2e9, 2e9, 1))
  logical_branch <- bt_design(~ factor(ifelse(age > 10, age, FALSE)), d)
  expect_identical(each(logical_branch, data.frame(age = c(10, 30))), c("0", "30"))
  expect_equal(bt_design_at(design, new)[, -1L], cbind(new$age + new$dose, new$age - new$dose, c(2e9, 0, 30.25)), ignore_attr = TRUE)
  expect_error(bt_design_at(bt_design(~ log(age), d), data.frame(age = c(1, 2.5, -1, -1.5))), "2 of 4 rows", class = "BayesTools_design_input")
  expect_error(bt_design(~ factor(dose, levels = c("50000", "1e+05", "2e+05")), d), "\"100000\" for an integer", class = "BayesTools_design_level")
  d$dose <- as.double(d$dose)
  expect_error(bt_design(~ factor(dose, c("50000", "100000", "2e+05")), d), "\"1e+05\" for another number", fixed = TRUE, class = "BayesTools_design_level")
  # Labels alone are not levels.
  labelled <- bt_design(~ factor(dose, labels = c("low", "mid", "high")), d)
  refusal <- expect_error(bt_design_at(labelled, data.frame(dose = 75000)), class = "BayesTools_design_level")
  expect_no_match(conditionMessage(refusal), "spelling")
  # Rows with and without fractions in an integer column
  d$dose <- as.integer(d$dose)
  design <- bt_design(~ factor(dose), d)
  expect_error(bt_design_at(design, data.frame(dose = c(50000, 60000.5))), class = "BayesTools_design_level")
})

test_that("a design keeps the number format of its session", {
  d <- data.frame(age = c(20, 30, 40, 50), site = c(100000, 1.5, 1.5, 5678), home = c("1,5", "100000", "1,5", "5678"))
  new <- data.frame(age = 35, site = c(100000, 1.5), home = c("100000", "1,5"))
  for (parsing in c("declared", "R")) {
    old <- options(scipen = 999, OutDec = ",")
    design <- tryCatch(bt_design(~ log(age) + factor(site == home), d, contrast = "treatment", formula_parsing = parsing), finally = options(old))
    original <- bt_original_design(design, d)
    expect_identical(options("scipen", "OutDec"), old)
    for (rows in list(4:1, 2:4)) {
      expect_error(bt_original_design(design, d[rows, ]), class = "BayesTools_design_input")
      expect_identical(options("scipen", "OutDec"), old)
    }
    expect_equal(unname(bt_design_at(design, new)[, 3L]), c(1, 1))
    expect_equal(unname(bt_design_at(original$design, new) %*% original$basis), unname(bt_design_at(design, new)))
    expect_identical(options("scipen", "OutDec"), old)
  }
})

test_that("a numeric predictor is crossed with the factor that reads its column", {
  d <- data.frame(x = c(1, 2, 3, 4), z = c(0, 3, 2, 1))
  design <- bt_design(~ x * factor(x > z), d, scale = FALSE)
  expect_equal(bt_grid(design, "x:factor(x > z)"), expand.grid(x = c(1, 2), z = c(0, 3)), ignore_attr = TRUE)
  # The settings give every combination that the data have.
  set.seed(2)
  d <- data.frame(age = round(runif(40, 20, 60)), onset = round(runif(40, 10, 50)))
  design <- bt_design(~ age * factor(age > onset) * factor(onset > 35), d)
  first <- d[!duplicated(bt_design_levels(design, d)), ]
  expect_identical(nrow(first), 4L)
  crossed <- expand.grid(lapply(first, function(x) sort(unique(x))))
  term <- "age:factor(age > onset):factor(onset > 35)"
  expect_equal(bt_grid(design, term), crossed, ignore_attr = TRUE)
  # factor(onset) in another term keeps all of these settings.
  design <- bt_design(~ age * factor(age > onset) * factor(onset > 35) + factor(onset), d)
  expect_equal(bt_grid(design, term), crossed, ignore_attr = TRUE)
})

test_that("levels at new rows use the quantities of the training data", {
  d <- data.frame(age = rep(c(42, 44), 6), onset = rep(c(32, 40), each = 6), g = rep(c("a", "b", "b"), 4))
  design <- bt_design(~ cut(scale(age - onset), c(-5, 0, 5)) + factor(age > median(age)) + cut(age, c(0, 43, 45)) + g, d)
  levels <- bt_design_levels(design, d)
  expect_identical(names(levels), names(design$levels))
  expect_identical(bt_design_levels(design, d[7L, ])[1L, ], levels[7L, ], ignore_attr = "row.names")
  value <- (d$age - d$onset - mean(d$age - d$onset)) / stats::sd(d$age - d$onset)
  expect_identical(as.character(levels[[1L]]), as.character(cut(value, c(-5, 0, 5))))
  expect_identical(as.character(levels[[2L]]), as.character(d$age > 43))
  new <- bt_design_levels(design, data.frame(age = c(42, 60), onset = 32, g = c("b", "c")))
  expect_identical(is.na(new[[3L]]), c(FALSE, TRUE))
  expect_identical(is.na(new$g), c(FALSE, TRUE))
  expect_error(bt_design_levels(design, d["age"]), "Missing design columns", class = "BayesTools_design_input")
})

test_that("reference grids vary the data columns", {
  d <- transform_data()
  design <- bt_design(~ log(x) + factor(k) + cut(z, c(-Inf, 3, Inf)), d)
  grid <- bt_grid(design, "log(x)")
  expect_identical(names(grid), c("x", "k", "z"))
  expect_equal(grid$x, c(max(min(d$x), mean(d$x) - stats::sd(d$x)), mean(d$x), mean(d$x) + stats::sd(d$x)))
  expect_identical(bt_grid(design, "factor(k)")$k, c(4, 6, 8))
  expect_identical(nrow(bt_grid(design, "cut(z, c(-Inf, 3, Inf))")), 2L)
  # each term has its own examples, and factor() only the levels of the data
  two <- bt_design(~ cut(t, c(0, 10, 40)) + cut(t, c(0, 20, 30, 40)), d)
  expect_identical(vapply(unique(two$terms)[2:3], function(term) nrow(bt_grid(two, term)), 1L, USE.NAMES = FALSE), 2:3)
  named <- bt_design(~ factor(levels = c(4, 6, 8), x = k), d)
  expect_identical(bt_grid(named, named$terms[2L])$k, c(4, 6, 8))
  unused <- bt_design(~ factor(f), subset(d, f != "c"))
  expect_identical(nrow(bt_design_at(unused, bt_grid(unused, "factor(f)"))), 2L)
  for (formula in list(~ f + factor(f):x, ~ as.factor(f), ~ factor(f, levels = c("a", "b", "c")))) {
    unused <- bt_design(formula, subset(d, f != "c"), contrast = "treatment", scale = FALSE)
    term <- utils::tail(unused$terms, 1L)
    cells <- nlevels(factor(bt_grid(unused, term)$f))
    expect_identical(cells, if (grepl(":", term)) 2L else 3L)
    expect_identical(anyNA(bt_design_at(unused, bt_grid(unused, term))), FALSE)
  }
  # a level without data stays when each predictor has a value there
  unused <- bt_design(~ f + ifelse(f == "a", z, 0), subset(d, f != "c"))
  expect_identical(levels(bt_grid(unused, "f")$f), c("a", "b", "c"))
  unused <- bt_design(~ ifelse(f == "a", "A", ifelse(f == "b", "B", "other")), subset(d, f != "c"))
  expect_identical(levels(bt_grid(unused, unused$terms[2L])$f), c("a", "b"))
  for (formula in list(~ factor((k)) + z, ~ factor(k - 1) + z)) {
    own <- bt_design(formula, d)
    expect_identical(bt_grid(own, own$terms[2L])$k, c(4, 6, 8))
    expect_no_error(bt_design_at(own, bt_grid(own, "z")))
  }
  shared <- bt_design(~ factor(k) + cut(k, c(0, 5, 10)):z, d)
  expect_identical(nrow(bt_grid(shared, "cut(k, c(0, 5, 10)):z")), 6L)
  expect_identical(bt_grid(shared, "factor(k)")$k, c(4, 6, 8))
})

test_that("unsupported calls and values are refused", {
  d <- transform_data()
  p <- 2
  for (formula in list(~ te(x), ~ splines::ns(x, 2), ~ stats::poly(x, 2), ~ (1 | f), ~ I(system("echo")))) {
    expect_error(bt_design(formula, d), "not available in a formula", class = "BayesTools_design_function")
  }
  for (formula in list(~ log(z - 10), ~ I(x^p), ~ I(c(1, 2) * x), ~ cut(x, 3), ~ cut(x, c(.5, 1)), ~ I(poly(x, 2)^2), ~ offset(x),
                       ~ I(2), ~ mean(x), ~ poly(x, 50), ~ log(f), ~ poly(x, 2, simple = TRUE), ~ log(x, ),
                       ~ I(ns(x, 2)), ~ ns(f, 2), ~ ns(x, z), ~ ns(3, x), ~ bs(x, 5, derivs = 1))) {
    expect_error(bt_design(formula, d), class = "BayesTools_design_error", label = format(formula))
  }
  expect_error(bt_design(~ log(z - 3), d), "no finite value in [0-9]+ of 40 rows", class = "BayesTools_design_input")
  design <- bt_design(~ log(x) + factor(k) + I(f == "a"), d)
  expect_error(bt_design_at(design, transform(d, x = -1)), "log\\(x\\)", class = "BayesTools_design_input")
  expect_error(bt_design_at(design, transform(d, k = 5)), "factor\\(k\\)", class = "BayesTools_design_level")
  expect_error(bt_design_at(design, transform(d, f = "q")), class = "BayesTools_design_level")
  expect_error(bt_design_at(design, d["x"]), "Missing design columns: k, f", class = "BayesTools_design_input")
})

test_that("new data have the types and levels of the training data", {
  d <- data.frame(o = factor(rep_len(c("low", "med", "high"), 9), levels = c("low", "med", "high"), ordered = TRUE),
                  s = rep_len(c("u", "v", "w"), 9), x = 1:9 + 0, flag = rep_len(c(TRUE, FALSE), 9))
  for (formula in list(~ poly(o, 2), ~ I(o >= "med"), ~ ifelse(s == "u", "v", s), ~ I(flag * x), ~ factor(o))) {
    design <- bt_design(formula, d, scale = FALSE)
    rows <- c(2L, 3L, 8L)
    expected <- design$matrix[rows, , drop = FALSE]
    new <- transform(d[rows, ], o = droplevels(o), s = factor(s), flag = factor(flag))
    expect_equal(unname(bt_design_at(design, new)), unname(expected), label = format(formula))
    new$o <- factor(as.character(new$o), levels = c("high", "med"), ordered = TRUE)
    expect_equal(unname(bt_design_at(design, new)), unname(expected), label = format(formula))
    for (term in unique(design$terms)) expect_true(all(is.finite(bt_design_at(design, bt_grid(design, term)))), label = format(formula))
  }
  design <- bt_design(~ I(x > 5), d)
  expect_error(bt_design_at(design, data.frame(x = c("2", "10"))), "numeric values of x", class = "BayesTools_design_input")
  # one row can select a branch of another type
  for (formula in list(~ ifelse(x < 3, "low", x), ~ ifelse(flag, x, FALSE), ~ I(ifelse(x < 3, "low", x) > 9),
                       ~ factor(ifelse(flag, x, FALSE)), ~ cut(ifelse(flag, x, FALSE), c(-1, 4, 12)))) {
    design <- bt_design(formula, d, scale = FALSE)
    each <- do.call(rbind, lapply(1:9, function(i) bt_design_at(design, d[i, ])))
    expect_identical(unname(each), unname(design$matrix))
  }
  positive <- bt_design(~ ifelse(x > 0, x, "99"), d)
  expect_error(bt_design_at(positive, data.frame(x = -1)), class = "BayesTools_design_input")
  logical <- bt_design(~ I(ifelse(x > 0, flag, "unknown") == 1), d)
  expect_error(bt_design_at(logical, transform(d, x = -x)), class = "BayesTools_design_input")
  # these calls would give a row the values of the first row
  for (formula in list(~ qnorm(x / 10, lower.tail = flag), ~ pnorm(x, 0, 1, flag), ~ plogis(x, log.p = flag),
                       ~ I(x + ifelse(sd(x) > 0, scale(x), 0)))) {
    expect_error(bt_design(formula, d), class = "BayesTools_design_input")
  }
  tail <- bt_design(~ qnorm(x / 10, lower.tail = FALSE), d, scale = FALSE)
  expect_equal(unname(tail$matrix[, 2L]), stats::qnorm(d$x / 10, lower.tail = FALSE))
  # columns with dimensions are refused, also when a call would read one of their columns
  for (name in c("flag", "s")) {
    design <- bt_design(if (name == "flag") ~ ifelse(x < 6, flag, FALSE) else ~ ifelse(x < 6, s, "u"), d)
    new <- d[1:3, ]
    new[[name]] <- cbind(new[[name]], rev(new[[name]]))
    expect_error(bt_design_at(design, new), class = "BayesTools_design_input")
  }
  scalar <- bt_design(~ x + log(x), d)
  new <- d[1:3, ]
  new$x <- cbind(1:3, 4:6)
  expect_error(bt_design_at(scalar, new), class = "BayesTools_design_input")
  expect_error(bt_design_at(bt_design(~ x, d), new), class = "BayesTools_design_input")
  expect_error(bt_design(~ I(s * x), d), class = "BayesTools_design_input")
  expect_error(bt_design(~ I(o * x), d), "no finite value in 9 of 9", class = "BayesTools_design_input")
})

test_that("a data column takes precedence over a constant", {
  d <- data.frame(x = 1:4 + 0, pi = c(.2, .4, .7, .9))
  design <- bt_design(~ I(pi * x), d, scale = FALSE)
  expect_identical(design$inputs, c("pi", "x"))
  expect_equal(unname(design$matrix[, 2L]), d$pi * d$x)
  expect_equal(unname(bt_design(~ I(pi * x), d["x"], scale = FALSE)$matrix[, 2L]), base::pi * d$x)
  expect_identical(bt_formula_axes(~ I(pi * x))[[1L]]$sources, "x")
  expect_identical(bt_formula_axes(~ I(pi * x), columns = names(d))[[1L]]$sources, c("pi", "x"))
  expect_error(bt_formula_axes(~ I(x^p), columns = names(d)), "Missing design columns: p", class = "BayesTools_design_input")
  expect_error(bt_formula_axes(~ log(x), list(x = 1:4)), class = "BayesTools_design_error")
})

test_that("logical transformations are factors in every design", {
  d <- transform_data()
  d$g <- factor(d$x > 1)
  for (scale in c(TRUE, FALSE)) for (random in c(TRUE, FALSE)) for (parsing in c("declared", "R")) {
    design <- function(formula) bt_design(formula, d, scale = scale, random = random, formula_parsing = parsing, contrast = "treatment")
    call <- design(~ 0 + I(x > 1) + z)
    expect_identical(unname(call$matrix), unname(design(~ 0 + g + z)$matrix))
    expect_identical(bt_original_design(call, d)$design$levels[["I(x > 1)"]], c("FALSE", "TRUE"))
  }
})

test_that("term names are matched with the suffix of a coefficient", {
  known <- c("poly(x, 2)[1]", "poly(x, 2)[2]", "f:poly(x, 2)[1]", "factor(k)6")
  expect_identical(bt_match_terms(c("poly(x,2)[2]", "poly( x,2 )[1]:f", "factor( k )6", "poly(x,2)"), known),
                   c("poly(x, 2)[2]", "f:poly(x, 2)[1]", "factor(k)6", "poly(x,2)"))
  expect_identical(bt_match_terms(character(), known), character())
  known <- c("poly(x, 2):z", "log(x) > 1", "(x + z) > 4", "cut(z, c(0, 3), right = FALSE)[0,3)", "x > 1")
  expect_identical(bt_match_terms(c("poly(x,2L) : z", "log(x)>1", "(x+z)>4", "cut(z, c(0,3), right=FALSE)[0,3)", "(x>1)"), known), known)
})

test_that("ordered effects and level draws keep the columns of a polynomial apart", {
  d <- transform_data()
  design <- bt_design(~ f:poly(x, 2), d, scale = FALSE, contrast = "cumulative")
  term <- "f:poly(x, 2)"
  set.seed(1)
  x <- as.matrix(bt_structured_rng(design, stats::setNames(list(prior_ordered(prior("point", list(1)))), term), 20L))
  ids <- design$ids[design$terms == term]
  column <- design$columns[ids, "poly(x, 2)"]
  for (j in 1:2) expect_equal(unname(rowSums(x[, ids[column == j]])), rep(1, 20L))
  expect_no_error(bt_structured_rng(design, stats::setNames(list(prior_ordered(prior("point", list(1)),
                                    allocation = c(.3, .7))), term), 2L))

  skip_if_not_installed("rjags")
  design <- bt_design(~ f:poly(x, 2), d, contrast = "treatment")
  priors <- list(intercept = prior("normal", list(0, 1)))
  priors[[term]] <- prior_regularized("ridge", 1, contrast = "treatment")
  model <- bt_regression(design, character(), list(), stats::setNames(priors[design$terms], design$ids),
                         gaussian = list(likelihood = bt_gaussian(design, d$z), sd = "1"))
  fit <- bt_fit(model, chains = 1, sample = 100,
                burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  levels <- bt_structured_draws(fit, term, "levels")
  draws <- bt_structured_draws(fit, term)
  expect_true(all(bt_structured_draws(fit, term, "sd") == 1))
  expect_identical(ncol(levels), 2L * nlevels(d$f))
  expect_equal(max(abs(levels[, 2:3] - draws[, design$columns[colnames(draws), 2L] == 1L][, 1:2])), 0)
})

test_that("level selectors can be quoted and follow a comparison", {
  resolve <- function(label) list(weights = stats::setNames(1, label), offset = 0)
  expect_identical(bt_tokens("cut(x, c(0,4))['(0,4]'] > f['a>b']", ">", outside = TRUE)$terms, c("cut(x, c(0,4))['(0,4]']", "f['a>b']"))
  expect_identical(names(bt_affine("cut(x, 1)['(0,4]']", resolve, calls = "cut")$weights), "cut(x, 1)[\"(0,4]\"]")
  expect_identical(names(bt_affine("f['a b'] - g[dif: 'c']", resolve)$weights), c("f[a b]", "g[dif: c]"))
  expect_identical(names(bt_affine("(x > 1)[TRUE]", resolve)$weights), "x > 1[TRUE]")
  expect_error(bt_affine("(x + 1)[TRUE]", resolve), class = "bt_error")
  expect_identical(names(bt_affine("ifelse(s == \"Washington, DC\", x, 0)", resolve, calls = "ifelse")$weights),
                   "ifelse(s == \"Washington, DC\",x,0)")
  expect_identical(names(bt_affine("bin['(0,4]'] - s[\"O'Brien\"]", resolve)$weights), c("bin[\"(0,4]\"]", "s[\"O'Brien\"]"))
  expect_identical(names(bt_affine("factor(k)[-1]", resolve, calls = "factor")$weights), "factor(k)[-1]")
})

test_that("names with levels match in any order of the predictors", {
  known <- c("f[dif: a]:h[dif: b]", "f[dif: b]:h[dif: a]", "f[\"a:b\"]:x", "poly(x, 2)[1]:f[b]")
  expect_equal(bt_match_terms(c("h[dif: b]:f[dif: a]", "h[dif: a]:f[dif: b]", "x:f[\"a:b\"]", "f[b]:poly(x,2)[1]"), known), known)
  expect_equal(bt_match_terms("h[dif: c]:f[dif: a]", known), "h[dif: c]:f[dif: a]")
})

test_that("the columns of a basis have numbers in brackets and old names are refused", {
  data <- data.frame(x = c(1, 2, 4, 7, 11, 13), l = TRUE, n = 1:6)
  expect_equal(bt_coefficients(bt_design(~ poly(x, 1) + log(x), data))$labels, c("intercept", "poly(x, 1)[1]", "log(x)"))
  expect_equal(bt_coefficients(bt_design(~ ns(x, 2), data))$labels[2:3], paste0("ns(x, 2)[", 1:2, "]"))
  expect_error(bt_match_terms("poly(x, 2)1", c("poly(x, 2)", "x")), "poly(x, 2)[1]", fixed = TRUE, class = "BayesTools_cell_input")
  expect_error(bt_affine("poly(x, 2)2 - x", identity), "The columns of poly(x, 2) have their number in brackets, as in poly(x, 2)[1].", fixed = TRUE)
  expect_error(bt_affine("mu_poly(x, 2)2 > 0", identity), "as in poly(x, 2)[1].", fixed = TRUE)
  # A logical predictor has two levels, also if the data have one.
  axes <- bt_formula_axes(~ l + I(n > 0), data)
  expect_equal(vapply(axes, `[[`, 0L, "columns"), c(l = 2L, "I(n > 0)" = 2L))
})
