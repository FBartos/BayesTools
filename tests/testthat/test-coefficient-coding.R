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
  }
  check(bt_design(~ f, d, contrast = "treatment", random = TRUE))
  check(bt_design(~ x, d, contrast = "treatment", random = TRUE), correlation = prior("point", list(-.4)))
})

# The covariance of the coefficients in draws of a plan
plan_covariance <- function(plan, weights) {
  i <- plan$pairs[, 1L]
  j <- plan$pairs[, 2L]
  function(x, y) drop(weights %*% (x[i] * y[j] + (i != j) * x[j] * y[i]))
}

test_that("levels have SDs and correlations of their own where a change of the origin separates them", {
  d <- coding_data()
  reported <- function(formula, structure = "us", contrast = "meandif", coding = "effects", ...) {
    design <- bt_design(formula, d, contrast = contrast, random = TRUE, ...)
    original <- bt_original_design(design, d)
    bt_random_coefficients(original$design, structure, coding, original$basis, list(design))
  }
  expect_identical(quantity_names(reported(~ f * x, "diag")),
                   c("sd(intercept)", "sd(f)", "sd(x)", "sd(f:x)", "cor(intercept,x)", "cor(f[dif: a],f[dif: a]:x)", "cor(f[dif: a],f[dif: b]:x)",
                     "cor(f[dif: a],f[dif: c]:x)", "cor(f[dif: b],f[dif: a]:x)", "cor(f[dif: b],f[dif: b]:x)", "cor(f[dif: b],f[dif: c]:x)",
                     "cor(f[dif: c],f[dif: a]:x)", "cor(f[dif: c],f[dif: b]:x)", "cor(f[dif: c],f[dif: c]:x)"))
  rows <- quantity_names(reported(~ f * x))
  expect_identical(rows[1:6], c("sd(intercept)", "sd(f[dif: a])", "sd(f[dif: b])", "sd(f[dif: c])", "sd(x)", "sd(f:x)"))
  expect_true(all(c("cor(f[dif: a],f[dif: b])", "cor(f[dif: a],f[dif: c])", "cor(f[dif: b],f[dif: c])", "total(intercept,f)", "total(x,f)") %in% rows))
  expect_false(any(grepl("f[dif: a]:x,f[dif: b]:x", rows, fixed = TRUE)))
  # Two levels have opposite deviations.
  rows <- quantity_names(reported(~ g * x))
  expect_true("sd(g)" %in% rows)
  expect_false("cor(g[dif: u],g[dif: v])" %in% rows)
  # Without a shift nothing changes.
  expect_identical(quantity_names(reported(~ f * x, scale = TRUE, center = FALSE)),
                   quantity_names(bt_random_coefficients(bt_design(~ f * x, d, contrast = "meandif", random = TRUE))))
  expect_true(all(c("sd(f{1})", "sd(f{2})", "cor(f{1},f{2})") %in% quantity_names(reported(~ f * x, coding = "raw"))))
})

test_that("quantities in original units are those of the converted covariance", {
  d <- coding_data()
  design <- bt_design(~ f * x, d, contrast = "orthonormal", random = TRUE, scale = TRUE)
  original <- bt_original_design(design, d)
  set.seed(2)
  G <- isotropic_covariance(design)
  V <- original$basis %*% G %*% t(original$basis)
  product <- function(x, y) drop(t(x) %*% G %*% y)
  C <- original$design$contrasts$f[, sort(unique(original$design$columns[original$design$terms == "f", "f"]))]
  own <- which(original$design$terms == "f")
  levels <- C %*% V[own, own] %*% t(C)
  quantities <- bt_random_coefficients(original$design, basis = original$basis, fitted = list(design))
  values <- stats::setNames(vapply(quantities, bt_random_values, 0, product), quantity_names(quantities))
  expect_equal(unname(values[paste0("sd(f[dif: ", c("a", "b", "c"), "])")]), sqrt(diag(levels)))
  expect_equal(values[["cor(f[dif: a],f[dif: c])"]], stats::cov2cor(levels)[1, 3])
  expect_equal(values[["total(intercept,f)"]], sqrt(drop(V[1, own] %*% solve(V[own, own]) %*% V[own, 1]) / V[1, 1]))
  # A correlation of .4 with each of two correlated directions (Astra's example)
  expect_lt(values[["total(intercept,f)"]], 1)
  W <- matrix(c(1, .4, .4, .4, 1, .4, .4, .4, 1), 3)
  quantity <- list(type = "total", left = diag(3)[1L, , drop = FALSE], right = diag(3)[2:3, ])
  expect_equal(bt_random_values(quantity, function(x, y) drop(x %*% W %*% y)), sqrt(2 * .4^2 / 1.4))
  quantity$right <- rbind(diag(3)[2:3, ], c(0, 1, 1))
  expect_equal(bt_random_values(quantity, function(x, y) drop(x %*% W %*% y)), sqrt(2 * .4^2 / 1.4))
})

test_that("a short random formula reports the complete one with SDs of zero", {
  d <- coding_data()
  d$z <- seq_len(nrow(d)) %% 7 - 1
  for (structure in c("us", "diag")) {
    short <- bt_design(~ x:z, d, random = TRUE, scale = TRUE)
    full <- bt_design(~ x * z, d, random = TRUE, scale = TRUE)
    G <- matrix(c(.5, .1, .1, .3) * if (structure == "us") 1 else c(1, 0, 0, 1), 2)
    zero <- matrix(0, 4, 4)
    zero[c(1, 4), c(1, 4)] <- G
    values <- function(design, G) {
      original <- bt_original_design(design, d)
      q <- bt_random_coefficients(original$design, structure, basis = original$basis, fitted = list(design))
      expect_identical(vapply(q, `[[`, NA, "added"), vapply(q, function(one) any(!one$term %in% design$terms), NA))
      stats::setNames(vapply(q, bt_random_values, 0, function(x, y) drop(x %*% G %*% y)), quantity_names(q))
    }
    expect_equal(values(short, G), values(full, zero))
    expect_equal(abs(values(short, G)[["cor(x,x:z)"]]), 1)
  }
  # Independent terms with one group are the uncorrelated term.
  apart <- list(bt_design(~ 1, d, random = TRUE), bt_design(~ 0 + x, d, random = TRUE, scale = TRUE))
  one <- bt_design(~ x, d, random = TRUE, scale = TRUE)
  together <- bt_original_designs(apart, d)[[1L]]
  original <- bt_original_design(one, d)
  expect_equal(bt_random_coefficients(together$design, c("us", "us"), basis = together$basis, fitted = apart),
               bt_random_coefficients(original$design, "diag", basis = original$basis, fitted = list(one)))
})

test_that("priors in original units agree with prior draws", {
  d <- coding_data()
  d$x <- d$x + 2
  design <- bt_design(~ f * x, d, contrast = "orthonormal", random = TRUE, scale = TRUE)
  original <- bt_original_design(design, d)
  plan <- bt_covariance(design$matrix, diag(nrow(d)), "us", prior_lkj(1.5), design = design, units = bt_random_units(design))
  set.seed(4)
  n <- 40000L
  sample <- function(laws, n) vapply(laws, bt_rng, numeric(n), n = n)
  covariance <- function(x) plan_covariance(plan, bt_covariance_at(plan, x)$weights)
  drawn <- covariance(sample(plan$laws, n))
  quantities <- bt_random_coefficients(original$design, basis = original$basis, fitted = list(design))
  names(quantities) <- quantity_names(quantities)
  free <- vapply(quantities, function(quantity) !is.null(bt_random_law(quantity, plan)), NA)
  expect_identical(names(quantities)[free & grepl("intercept|sd", names(quantities))],
                   c("sd(x)", "sd(f:x)", "cor(intercept,f[dif: a])", "cor(intercept,f[dif: b])", "cor(intercept,f[dif: c])", "total(intercept,f)",
                     "cor(intercept,f[dif: a]:x)", "cor(intercept,f[dif: b]:x)", "cor(intercept,f[dif: c]:x)", "total(intercept,f:x)"))
  check <- function(below, values, at) expect_lt(max(abs(below - vapply(at, function(t) mean(values < t), 0))), 4.5 * sqrt(.25 / n) + .002)
  for (name in c("cor(intercept,f[dif: b])", "total(intercept,f)", "cor(x,f[dif: c])")) {
    prior <- bt_random_law(quantities[[name]], plan)
    at <- c(.2, .5)
    check(if (prior$root) bt_law_probability(prior$law, at^2)$below else bt_law_probability(prior$law, at, prior$slope, prior$shift)$below,
          bt_random_values(quantities[[name]], drawn), at)
  }
  for (name in c("sd(intercept)", "sd(f[dif: a])", "cor(intercept,x)", "cor(f[dif: a],f[dif: b])", "cor(f[dif: a],f[dif: a]:x)")) {
    law <- bt_derived_law(function(x) bt_random_values(quantities[[name]], covariance(x)), plan$laws, draws = 1024)
    values <- bt_random_values(quantities[[name]], drawn)
    check(law(stats::quantile(values, c(.2, .5, .8)))$below, values, stats::quantile(values, c(.2, .5, .8)))
  }
})

test_that("total and shares follow the reported SDs", {
  d <- coding_data()
  design <- bt_design(~ x, d, random = TRUE, scale = TRUE)
  original <- bt_original_design(design, d)
  G <- matrix(c(.4, .1, .1, .2), 2)
  quantities <- bt_random_coefficients(original$design, basis = original$basis, fitted = list(design))
  out <- bt_random_shares(quantities[1:2], function(x, y) rep(drop(x %*% G %*% y), 3))
  V <- unname(diag(original$basis %*% G %*% t(original$basis)))
  expect_equal(out$total, rep(sqrt(mean(V)), 3))
  expect_equal(unname(out$shares[2, ]), V / sum(V))
  expect_error(bt_random_shares(quantities, identity), class = "bt_invalid_model")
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

test_that("random effects of an ordered factor show the differences from the first level", {
  data <- expand.grid(o = factor(c("a", "b", "c"), ordered = TRUE), x = 1:3)
  design <- bt_design(~ o, data, contrast = "cumulative", random = TRUE)
  name <- function(quantities) vapply(quantities, function(q) paste0(q$type, "(", paste(q$term, collapse = ","), ")"), "")
  quantities <- bt_random_coefficients(design)
  names(quantities) <- name(quantities)
  expect_named(quantities, c("sd(intercept)", "sd(o[b])", "sd(o[c])", "cor(intercept,o[b])", "cor(intercept,o[c])", "cor(o[b],o[c])"))
  G <- crossprod(matrix(c(1, .2, -.3, .4, .8, .1, .2, -.5, .7), 3L))
  covariance <- function(x, y) drop(x %*% G %*% y)
  expect_equal(bt_random_values(quantities[["sd(o[c])"]], covariance), sqrt(G[2, 2] + G[3, 3] + 2 * G[2, 3]))
  expect_equal(name(bt_random_coefficients(design, coding = "raw"))[1:3], c("sd(intercept)", "sd(o{1})", "sd(o{2})"))
  # Independent steps
  quantities <- bt_random_coefficients(design, "diag")
  names(quantities) <- name(quantities)
  expect_named(quantities, c("sd(intercept)", "sd(o[b])", "sd(o[c])", "cor(o[b],o[c])"))
  expect_equal(quantities[["cor(o[b],o[c])"]]$support, c(0, 1))
})

test_that("the levels of an ordered factor name the steps that they contain", {
  data <- expand.grid(o = factor(c("a", "b", "c"), ordered = TRUE), f = factor(c("u", "v", "w")))
  own <- function(contrast) {
    quantities <- bt_random_coefficients(bt_design(~ o, data, contrast = contrast, random = TRUE))
    stats::setNames(lapply(quantities, `[[`, "own"), vapply(quantities, function(q) toString(q$term), ""))
  }
  out <- own("cumulative")
  expect_identical(out[c("o[b]", "o[c]", "intercept, o[b]", "o[b], o[c]")],
                   list("o[b]" = list(2L), "o[c]" = list(2:3), "intercept, o[b]" = list(1L, 2L), "o[b], o[c]" = list(2L, 2:3)))
  out <- own("cumulative_levels")
  expect_identical(out[c("o[a]", "o[b]", "o[c]")], list("o[a]" = list(2L), "o[b]" = list(2:3), "o[c]" = list(2:4)))
  # A centered factor has no first level, at which the steps start.
  for (contrast in c("meandif", "orthonormal")) for (parsing in c("declared", "R")) {
    expect_error(bt_design(~ 1 + o:f, data, contrast = c(o = "cumulative", f = contrast), formula_parsing = parsing, random = TRUE),
                 "has no random effects. Use treatment contrasts for f", class = "BayesTools_contrast_prior")
  }
  expect_s3_class(bt_design(~ 1 + o:f, data, contrast = c(o = "cumulative", f = "treatment"), random = TRUE), "bt_design")
})

test_that("coefficients without variance leave the law of the others", {
  data <- data.frame(x = c(1, 2, 4, 7))
  designs <- list(bt_design(~ x, data, random = TRUE))
  original <- bt_original_designs(designs, data)[[1L]]
  quantities <- bt_random_coefficients(original$design, "diag", basis = original$basis, fitted = designs)
  plan <- bt_covariance(designs[[1L]]$matrix, diag(4), "diag", labels = designs[[1L]]$ids)
  expect_null(bt_random_law(quantities[[1L]], plan))
  law <- bt_random_law(quantities[[1L]], plan, c(TRUE, FALSE))
  expect_equal(law$multiplier, mean(data$x) / sd(data$x))
  expect_equal(law$component, 2L)
  expect_equal(quantities[[3L]]$support, c(-1, 0))
})
