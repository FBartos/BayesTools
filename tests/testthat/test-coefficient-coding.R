coding_data <- function() {
  expand.grid(f = factor(c("a", "b", "c")), g = factor(c("u", "v")), h = factor(1:4), x = c(1, 2, 4, 7))
}

quantity_names <- function(x) vapply(x, function(q) paste0(q$type, "(", paste(q$term, collapse = ","), ")"), "")

# A random covariance matrix in which the columns of each group are uncorrelated and have one SD
isotropic_covariance <- function(design, structure = "us") {
  p <- length(design$ids)
  units <- bt_random_units(design)
  plan <- bt_covariance(design$matrix, diag(nrow(design$matrix)), structure, design = design,
                        units = if (structure == "id") list() else units)
  draws <- vapply(plan$laws, function(law) bt_rng(law, 1L), 0)
  law <- bt_covariance_at(plan, t(draws))
  G <- matrix(0, p, p)
  G[plan$pairs] <- law$weights
  G[plan$pairs[, 2:1, drop = FALSE]] <- law$weights
  G
}

test_that("effects name levels and raw coefficients name design columns", {
  d <- coding_data()
  design <- bt_design(~ f * x + g, d, contrast = c(f = "meandif", g = "treatment"))
  effects <- bt_coefficients(design)
  raw <- bt_coefficients(design, "raw")
  expect_identical(effects$labels, c("intercept", "f[dif: a]", "f[dif: b]", "f[dif: c]", "x", "g[v]",
                                     "f[dif: a]:x", "f[dif: b]:x", "f[dif: c]:x"))
  expect_identical(raw$labels, c("intercept", "f{1}", "f{2}", "x", "g[v]", "f{1}:x", "f{2}:x"))
  expect_equal(unname(raw$matrix), diag(7))
  expect_identical(raw$terms, design$terms)
  expect_identical(bt_format_cell(effects$cells), effects$labels)
  # The coefficients of several codings of one factor are numbered within their term.
  design <- bt_design(~ f + f:g, d, contrast = "treatment", formula_parsing = "R")
  expect_identical(bt_coefficients(design, "raw")$labels,
                   c("intercept", "f[b]", "f[c]", "f[a]:g[v]", "f[b]:g[v]", "f[c]:g[v]"))
  # a polynomial numbers its columns
  design <- bt_design(~ f:poly(x, 2), d, contrast = "meandif")
  expect_identical(bt_coefficients(design, "raw")$labels[2:5], c("f{1}:poly(x, 2)[1]", "f{2}:poly(x, 2)[1]", "f{1}:poly(x, 2)[2]", "f{2}:poly(x, 2)[2]"))
  expect_identical(bt_coefficients(design)$labels[2:3], c("f[dif: a]:poly(x, 2)[1]", "f[dif: b]:poly(x, 2)[1]"))
})

test_that("effects are the contributions of a term at each level", {
  d <- coding_data()
  for (contrast in c("meandif", "orthonormal", "treatment", "independent", "cumulative")) {
    design <- bt_design(~ f * x, d, contrast = contrast, scale = FALSE)
    set.seed(1)
    beta <- stats::rnorm(length(design$ids))
    effects <- bt_coefficients(design)
    value <- stats::setNames(drop(effects$matrix %*% beta), effects$labels)
    own <- design$terms == "f:x"
    fitted <- drop(design$matrix[, own] %*% beta[own]) / d$x
    label <- if (contrast %in% c("meandif", "orthonormal")) paste0("f[dif: ", d$f, "]:x") else paste0("f[", d$f, "]:x")
    known <- label %in% names(value)
    expect_equal(unname(value[label[known]]), unname(fitted[known]))
    expect_true(all(abs(fitted[!known]) < 1e-12))
  }
})

test_that("the effects do not depend on the centered contrast", {
  d <- coding_data()
  meandif <- bt_design(~ f * x, d, contrast = "meandif")
  orthonormal <- bt_design(~ f * x, d, contrast = "orthonormal")
  set.seed(1)
  beta <- stats::rnorm(length(meandif$ids))
  same <- qr.solve(orthonormal$matrix, meandif$matrix %*% beta)
  expect_equal(bt_coefficients(meandif)$matrix %*% beta, bt_coefficients(orthonormal)$matrix %*% same,
               ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(beta, drop(same), check.attributes = FALSE)))
})

test_that("raw coefficients of ordered factors are their total and shares", {
  d <- data.frame(g = factor(rep(letters[1:3], 4)), x = rep(1:2, 6))
  design <- bt_design(~ g + g:x, d, contrast = "cumulative")
  law <- prior_ordered(prior("normal", list(0, 1)))
  fixed <- prior_ordered(prior("normal", list(0, 1)), c(.3, .7))
  model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = rep(0, 12)),
                         priors = list(intercept = prior("point", list(0)), g = law, "g:x" = fixed))
  raw <- bt_coefficients(design, "raw", model$structured$units)
  expect_identical(raw$labels, c("intercept", "g{total}", "g{total}:x"))
  expect_identical(raw$shares$label, c("g[share: b]", "g[share: c]"))
  expect_identical(raw$shares$term, c("g", "g"))
  expect_true(all(raw$shares$id %in% names(model$structured$monitor)))
  # The last level has the total effect.
  effects <- bt_coefficients(design)
  expect_identical(effects$labels, c("intercept", "g[b]", "g[c]", "g[b]:x", "g[c]:x"))
  expect_equal(raw$matrix["g{total}", ], effects$matrix["g[c]", ])
  # Without the units of the prior the increments are numbered columns.
  expect_identical(bt_coefficients(design, "raw")$labels[2:3], c("g{1}", "g{2}"))
  # Centering adds the interaction to the increments of g. Those of g:x only change their units.
  original <- bt_original_design(design, d)
  expect_false(all(original$basis[design$terms == "g", design$terms == "g:x"] == 0))
  shifted <- bt_coefficients(original$design, "raw", model$structured$units, original$basis)
  expect_identical(shifted$labels, c("intercept", "g{1}", "g{2}", "g{total}:x"))
  expect_null(shifted$shares)
  reported <- bt_coefficients(original$design, basis = original$basis)
  expect_equal(reported$matrix, bt_coefficients(original$design)$matrix %*% original$basis)
  expect_error(bt_coefficients(original$design, basis = unname(original$basis)), class = "bt_invalid_model")
})

test_that("random effects list every level and no correlation that is fixed", {
  d <- coding_data()
  for (contrast in c("meandif", "orthonormal")) {
    design <- bt_design(~ f, d, contrast = contrast, random = TRUE)
    expect_identical(quantity_names(bt_random_coefficients(design)),
                     c("sd(intercept)", "sd(f)", "cor(intercept,f[dif: a])", "cor(intercept,f[dif: b])",
                       "cor(intercept,f[dif: c])", "total(intercept,f)"))
    expect_identical(quantity_names(bt_random_coefficients(design, coding = "raw")),
                     c("sd(intercept)", "sd(f{1})", "sd(f{2})", "cor(intercept,f{1})", "cor(intercept,f{2})"))
    expect_identical(quantity_names(bt_random_coefficients(design, "diag")), c("sd(intercept)", "sd(f)"))
  }
  design <- bt_design(~ g, d, contrast = "meandif", random = TRUE)
  expect_identical(quantity_names(bt_random_coefficients(design)),
                   c("sd(intercept)", "sd(g)", "cor(intercept,g[dif: u])", "cor(intercept,g[dif: v])", "total(intercept,g)"))
  design <- bt_design(~ f, d, contrast = "treatment", random = TRUE)
  expect_identical(quantity_names(bt_random_coefficients(design)), quantity_names(bt_random_coefficients(design, coding = "raw")))
  expect_identical(quantity_names(bt_random_coefficients(design))[4:6],
                   c("cor(intercept,f[b])", "cor(intercept,f[c])", "cor(f[b],f[c])"))
  for (parsing in c("declared", "R")) {
    design <- bt_design(~ 0 + f, d, contrast = "meandif", random = TRUE, formula_parsing = parsing)
    expect_identical(quantity_names(bt_random_coefficients(design)), "sd(f)")
  }
  design <- bt_design(~ 0 + f, d, contrast = "treatment", random = TRUE, formula_parsing = "R")
  expect_identical(quantity_names(bt_random_coefficients(design))[c(1, 4)], c("sd(f[a])", "cor(f[a],f[b])"))
})

test_that("SDs and correlations are those of the level deviations", {
  d <- coding_data()
  for (contrast in c("meandif", "orthonormal")) for (formula in list(~ h, ~ x + h, ~ g + h)) {
    design <- bt_design(formula, d, contrast = c(h = contrast, g = "treatment")[intersect(c("h", "g"), all.vars(formula))], random = TRUE)
    set.seed(3)
    G <- isotropic_covariance(design)
    product <- function(x, y) drop(t(x) %*% G %*% y)
    # The covariance of the deviations from the design, without the coding of the package
    C <- design$contrasts$h[, sort(unique(design$columns[design$terms == "h", "h"]))]
    own <- which(design$terms == "h")
    levels <- C %*% G[own, own] %*% t(C)
    R <- stats::cov2cor(G)
    for (q in bt_random_coefficients(design)) {
      value <- bt_random_values(q, product)
      if (identical(q$term, "h")) expect_equal(rep(value, 4), sqrt(diag(levels)))
      if (q$type == "cor" && any(grepl("h[dif", q$term, fixed = TRUE))) {
        other <- match(sub("[v]", "", setdiff(q$term, grep("h[dif", q$term, fixed = TRUE, value = TRUE)), fixed = TRUE), design$terms)
        level <- as.integer(gsub("[^0-9]", "", grep("h[dif", q$term, fixed = TRUE, value = TRUE)))
        expect_equal(value, drop(C[level, ] %*% G[own, other]) / sqrt(levels[level, level] * G[other, other]))
      }
      if (q$type == "total") {
        other <- match(sub("[v]", "", q$term[1L], fixed = TRUE), design$terms)
        explained <- drop(G[other, own] %*% solve(G[own, own]) %*% G[own, other]) / G[other, other]
        expect_equal(value, sqrt(explained))
      }
    }
  }
})

test_that("random effects do not depend on a rotation of the contrast or the order of levels", {
  d <- coding_data()
  design <- bt_design(~ x + h, d, contrast = "orthonormal", random = TRUE)
  set.seed(5)
  G <- isotropic_covariance(design)
  values <- function(design, G, coding = "effects") {
    q <- bt_random_coefficients(design, coding = coding)
    stats::setNames(vapply(q, bt_random_values, 0, function(x, y) drop(t(x) %*% G %*% y)), quantity_names(q))
  }
  own <- which(design$terms == "h")
  Q <- diag(length(design$ids))
  Q[own, own] <- qr.Q(qr(matrix(stats::rnorm(9), 3)))
  rotated <- mget(ls(design), envir = design)
  position <- sort(unique(design$columns[own, "h"]))
  rotated$contrasts$h[, position] <- design$contrasts$h[, position] %*% t(Q[own, own])
  rotated <- bt_record("bt_design", rotated)
  expect_equal(values(rotated, Q %*% G %*% t(Q)), values(design, G), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(values(rotated, Q %*% G %*% t(Q), "raw"), values(design, G, "raw"))))

  reversed <- d
  reversed$h <- factor(d$h, rev(levels(d$h)))
  other <- bt_design(~ x + h, reversed, contrast = "orthonormal", random = TRUE)
  A <- qr.solve(other$matrix, design$matrix)
  again <- values(other, A %*% G %*% t(A))
  expect_equal(again[names(values(design, G))], values(design, G), tolerance = 1e-10)
})

test_that("priors of the reported SDs and correlations agree with prior draws", {
  d <- coding_data()
  set.seed(11)
  n <- 20000L
  check <- function(design, structure = "us", correlation = NULL) {
    plan <- bt_covariance(design$matrix, diag(nrow(design$matrix)), structure, correlation, design = design,
                          units = bt_random_units(design))
    draws <- vapply(plan$laws, function(law) bt_rng(law, n), numeric(n))
    law <- bt_covariance_at(plan, draws)
    product <- function(x, y) {
      i <- plan$pairs[, 1L]
      j <- plan$pairs[, 2L]
      drop(law$weights %*% (x[i] * y[j] + (i != j) * x[j] * y[i]))
    }
    for (q in bt_random_coefficients(design, structure)) {
      values <- bt_random_values(q, product)
      prior <- bt_random_law(q, plan)
      if (q$type == "sd") {
        expect_equal(values, law$sd[, match(prior$component, plan$sd_index)] * prior$multiplier)
        next
      }
      for (at in c(.15, .6)) {
        below <- if (prior$root) bt_law_probability(prior$law, at^2)$below else
          bt_law_probability(prior$law, at, prior$slope, prior$shift)$below
        expect_lt(abs(mean(values < at) - below), 4.5 * sqrt(below * (1 - below) / n) + 1e-12)
      }
    }
  }
  for (contrast in c("meandif", "orthonormal")) {
    check(bt_design(~ x + h, d, contrast = contrast, random = TRUE))
    check(bt_design(~ x + h, d, contrast = contrast, random = TRUE), correlation = prior_lkj(2.5))
    check(bt_design(~ h, d, contrast = contrast, random = TRUE), "diag")
    check(bt_design(~ g, d, contrast = contrast, random = TRUE))
    check(bt_design(~ 0 + x + g, d, contrast = contrast, random = TRUE), correlation = prior("uniform", list(-1, 1)))
    check(bt_design(~ 0 + x + g, d, contrast = contrast, random = TRUE), correlation = prior("point", list(-.4)))
  }
  check(bt_design(~ f, d, contrast = "treatment", random = TRUE))
})

test_that("a change of units or origin keeps only the quantities that stay one number", {
  d <- coding_data()
  design <- bt_design(~ 0 + f:x, d, contrast = "orthonormal", random = TRUE, center = FALSE)
  basis <- bt_basis(design)
  rows <- bt_random_coefficients(design, "diag", basis = basis)
  plan <- bt_covariance(design$matrix, diag(nrow(d)), "diag", design = design, units = bt_random_units(design))
  expect_identical(quantity_names(rows), "sd(f:x)")
  expect_equal(bt_random_law(rows[[1L]], plan)$multiplier, sqrt(2 / 3) / stats::sd(d$x), tolerance = 1e-2)

  # The deviation of a level at x = 0 adds its slope. It has one SD without
  # correlations, and its prior depends on two SDs.
  design <- bt_design(~ f * x, d, contrast = "meandif", random = TRUE)
  basis <- bt_basis(design)
  rows <- bt_random_coefficients(design, "diag", basis = basis)
  expect_true(all(c("sd(f)", "sd(f:x)") %in% quantity_names(rows)))
  plan <- bt_covariance(design$matrix, diag(nrow(d)), "diag", design = design, units = bt_random_units(design))
  expect_error(bt_random_law(rows[[match("sd(f)", quantity_names(rows))]], plan), class = "BayesTools_random_prior_unavailable")
  expect_identical(attr(rows, "omitted"), list())

  # Correlated effects of levels that are coded by indicators
  design <- bt_design(~ f + f:x, d, contrast = "meandif", random = TRUE, formula_parsing = "R")
  skip_if(nrow(bt_basis(design)) != length(design$ids))
  rows <- bt_random_coefficients(design, "us", basis = bt_basis(design))
  omitted <- quantity_names(attr(rows, "omitted"))
  expect_identical(omitted[[1L]], "sd(f)")
  expect_true(all(startsWith(omitted[-1L], "total(")))
  expect_false("sd(f)" %in% quantity_names(rows))
  expect_true("sd(f)" %in% quantity_names(bt_random_coefficients(design, "us")))
})

test_that("the priors of several centered factors in one block match draws of their covariance", {
  data <- expand.grid(f=factor(letters[1:3]),h=factor(1:4),x=c(-1,2))
  design <- bt_design(~ x+f+h,data,contrast="orthonormal",random=TRUE)
  plan <- bt_covariance(design$matrix,diag(nrow(data)),"us",prior_lkj(1.5),units=bt_random_units(design),design=design)
  set.seed(1)
  n <- 20000L
  draws <- vapply(plan$laws,function(law) bt_rng(law,n),numeric(n))
  law <- bt_covariance_at(plan,draws)
  covariance <- function(x,y) {
    cells <- x[plan$pairs[,1]]*y[plan$pairs[,2]]
    other <- x[plan$pairs[,2]]*y[plan$pairs[,1]]
    drop(law$weights %*% ifelse(plan$pairs[,1]==plan$pairs[,2],cells,cells+other))
  }
  quantities <- Filter(function(quantity) quantity$type!="sd",bt_random_coefficients(design))
  expect_length(quantities,1L+2L*(3L+1L)+2L*(4L+1L)+3L*4L)
  for (quantity in quantities) {
    values <- bt_random_values(quantity,covariance)
    prior <- bt_random_law(quantity,plan)
    for (at in c(.2,.5)) {
      above <- if (prior$root) bt_law_probability(prior$law,at^2)$above else bt_law_probability(prior$law,at,prior$slope,prior$shift)$above
      expect_lt(abs(mean(values>at)-above),4.5*sqrt(above*(1-above)/n))
    }
  }
})
