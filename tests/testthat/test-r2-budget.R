test_that("a program gives the same quantities to JAGS and to R", {
  p <- bt_program()
  p$primitive("a", prior("normal", list(0, 1)), .3, "label")
  p$primitive("never", prior("normal", list(0, 1)), 0)
  sticks <- p$partition(c("x", "z", "w"), c(1, 2, 3), "stick")
  amounts <- p$partition(c("x", "z"), c(1, 2), "amount", amounts = TRUE)
  total <- p$define("a * equals(a, 2)")
  expect_identical(p$events, c(a = "label"))
  expect_identical(names(p$nulls), "a")
  expect_identical(p$priors$never$distribution, "point")
  expect_equal(p$priors$stick1$parameters, list(alpha = 1, beta = 5))
  expect_equal(unlist(lapply(p$priors[c("amount1", "amount2")], function(law) law$parameters$shape), use.names = FALSE), 1:2)
  draws <- cbind(a = c(2, 3), stick1 = .5, stick2 = .2, amount1 = 1, amount2 = c(1, 3))
  values <- bt_program_values(p, draws)
  at <- function(ids) unname(vapply(ids, function(id) values[[id]], numeric(2)))
  expect_equal(at(sticks), matrix(c(.5, .1, .4), 2, 3, byrow = TRUE))
  expect_equal(at(amounts), cbind(c(.5, .25), c(.5, .75)))
  expect_equal(values[[total]], c(2, 0))
  expect_identical(bt_program_code(p)[[total]], paste(total, "<- a * equals(a, 2)"))
  bad <- "BayesTools_program_error"
  expect_error(p$primitive("a", prior("normal", list(0, 1))), "Duplicate", class = bad)
  expect_error(p$partition("x", 0, "s"), "positive concentration", class = bad)
  p$define("log(a - 5)")
  expect_error(suppressWarnings(bt_program_values(p, draws)), "Nonfinite", class = bad)
})

test_that("the prior laws of a budget describe its compiled quantities", {
  n <- 1e5
  close <- function(values, law) {
    at <- stats::quantile(values[values != 0], c(.15, .5, .9), names = FALSE)
    below <- vapply(at, function(q) mean(values < q), 0)
    expect_lt(max(abs(law(at)$below - below) / sqrt(below * (1 - below) / length(values))), 4.5)
    expect_equal(law(0)$atom, mean(values == 0), tolerance = .03)
  }
  concentration <- c(x = 1, f = 2, random_intercept = .5)
  half <- list(x = .6, "sd(x | g)" = .4, "sd(1 | h)" = .7)
  cases <- list(
    fixed = list(prior_R2(share = prior("beta", list(2, 1), list(.1, .9))), c(x = 1, f = 1)),
    remove = list(prior_R2(inclusion = half, concentration = concentration)),
    total = list(prior_R2(inclusion = .5, total_inclusion = .8)),
    redistribute = list(prior_R2(inclusion = half, concentration = concentration, gate_action = "redistribute")),
    absent = list(prior_R2(concentration = c(concentration, w = 1)), c(x = 1, f = 0)),
    many = list(prior_R2(inclusion = .3, concentration = c(concentration, a = 9, b = 30))),
    slopes = list(prior_R2(inclusion = half, share = prior("point", list(0)))),
    normal = list(prior_R2(kernel = "normal", concentration = .5)),
    normal_remove = list(prior_R2(kernel = "normal", inclusion = half, concentration = c(x = 1, f = .5, "sd(1 | g)" = .5, "sd(x | g)" = 2, "sd(1 | h)" = 1))),
    laplace = list(prior_R2(kernel = "laplace", inclusion = half, concentration = .5, gate_action = "redistribute")))
  for (case in cases) {
    case <- do.call(budget_model, if (length(case) > 1) list(case[[1]], terms = case[[2]]) else case)
    set.seed(2)
    draws <- budget_draws(case, n)
    leaves <- case$budget$leaves
    law <- function(...) bt_r2_law(case$model, case$budget, ...)
    variance <- vapply(leaves$amount, function(id) draws$values[[id]], numeric(n)) * draws$states
    explained <- rowSums(variance)
    row <- function(...) match(c(...), leaves$label)
    for (i in list(row("x"), row("sd(1 | g)"), row("sd(x | g)"), row("x", "sd(x | g)"), row("sd(1 | g)", "sd(1 | h)"), seq_len(nrow(leaves)))) {
      if (all(leaves$probability[i] == 0)) next
      close(rowSums(variance[, i, drop = FALSE]) / (1 + explained), law(i))
    }
    # The gates act on the SDs and the coefficients of the model.
    for (i in 1:3) {
      close(draws$values[[case$sd[i]]], law(row(c("sd(1 | g)", "sd(x | g)", "sd(1 | h)")[i]), "sd", scale = 1 / sqrt(case$moment[i])))
    }
    if (leaves$probability[row("f")] > 0) {
      contrast <- stats::setNames(c(.7, -1.3), case$design$ids[3:4])
      b <- drop(vapply(case$coefficients[3:4], function(id) draws$values[[id]], numeric(n)) %*% contrast)
      close(b, law(quantity = "coefficient", weights = contrast))
      open <- b != 0
      at <- stats::quantile(b[open], c(.2, .8), names = FALSE)
      expect_equal(law(quantity = "coefficient", weights = contrast, conditional = TRUE)(at)$below, c(.2, .8), tolerance = .03)
    }
  }
})

test_that("the variance of a factor with exchangeable contrasts counts all levels equally", {
  set.seed(1)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), c(2, 4, 12))), h = factor(rep_len(c("u", "v"), 18)), t = factor(rep_len(c("p", "q", "p"), 18)),
                  x = stats::rexp(18), z = stats::rnorm(18))
  w <- stats::runif(18)
  # The definition: every row of the data with every level of the factors
  balanced <- function(design, term, weights) {
    factors <- intersect(c("g", "h"), strsplit(term, ":", fixed = TRUE)[[1L]])
    cells <- expand.grid(design$levels[factors], stringsAsFactors = FALSE)
    rows <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
      d[factors] <- lapply(stats::setNames(nm = factors), function(v) factor(cells[i, v], levels(d[[v]])))
      bt_design_at(design, d)[, design$terms == term, drop = FALSE]
    }))
    stats::cov.wt(rows, rep(if (is.null(weights)) rep(1, 18) else weights, nrow(cells)), method = "ML")$cov
  }
  for (contrast in c("meandif", "orthonormal")) for (center in list(TRUE, FALSE, "columns")) for (weights in list(NULL, w)) {
    design <- bt_design(~ poly(x, 2) * g + x:z:g + g:h + t:g:x, d, contrast = c(g = contrast, h = contrast, t = "treatment"), center = center, weights = weights)
    for (term in c("g", "poly(x, 2):g", "x:z:g", "g:h", "g:t:x")) {
      term <- intersect(design$terms, c(term, "t:g:x", "x:g:t", "x:t:g", "g:x:t"))[1L]
      expect_equal(.r2_basis(design, term, weights, "exact")$moment, balanced(design, term, weights), ignore_attr = TRUE)
    }
  }
  # The curves of a smooth for each level have one SD and its share on average.
  design <- bt_design(~ s(x, k = 5) + g:smooth(s(x, k = 5)), d)
  term <- setdiff(design$terms[grepl("g", design$terms)], "intercept")
  basis <- .r2_basis(design, term, w, "smooth")
  expect_equal(basis$moment, balanced(design, term, w), ignore_attr = TRUE)
  expect_equal(basis$size, sum(diag(basis$moment)))
  # Other factors count their rows, also in the levels of the data.
  design <- bt_design(~ g, d, contrast = "treatment")
  expect_equal(.r2_basis(design, "g", NULL, "exact")$moment, stats::cov.wt(design$matrix[, 2:3], method = "ML")$cov, ignore_attr = TRUE)
  d$g <- factor(d$g, levels = c("a", "b", "c", "never"))
  design <- bt_design(~ g, d)
  expect_equal(.r2_basis(design, "g", NULL, "exact")$moment, diag(3) / 3, ignore_attr = TRUE)
  d$g[] <- "a"
  expect_error(.r2_basis(bt_design(~ g, d), "g", NULL, "exact"), "varying predictors", class = "BayesTools_r2_error")
  # A level of another factor without rows has no variance.
  d <- expand.grid(g = factor(c("a", "b", "c")), t = factor(c("p", "q"), levels = c("p", "q", "never")), rep = 1:3)
  design <- bt_design(~ g:t, d, contrast = c(g = "meandif", t = "treatment"))
  for (kernel in c("exact", "normal", "smooth")) {
    expect_error(.r2_basis(design, "g:t", NULL, kernel), "every level of its other factors", class = "BayesTools_r2_error")
  }
})

test_that("a factor with exchangeable contrasts has one exact share with every kernel", {
  d <- data.frame(g = factor(rep(c("a", "b", "c", "d"), c(1, 2, 5, 12))), x = sin(1:20))
  for (contrast in c("meandif", "orthonormal", "treatment")) for (kernel in c("exact", "normal", "laplace")) {
    design <- bt_design(~ x + g, d, contrast = contrast)
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(kernel = kernel, concentration = .5), design, c(x = 1, g = 1))
    one <- contrast != "treatment" || kernel == "exact"
    expect_equal(unname(budget$alpha), c(.5, if (one) .5 else 1.5))
    beta <- c(p$define("coefficient1"), bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "g"))
    p$primitive("intercept", prior("normal", list(0, 1)))
    model <- bt_regression(design, bt_program_code(p), list(), p$priors,
                           gaussian = list(likelihood = bt_gaussian(design, cos(1:20)), sd = "1", coefficients = beta))
    set.seed(1)
    draws <- vapply(names(model$priors), function(id) bt_rng(model$priors[[id]], 50), numeric(50))
    values <- bt_program_values(p, draws, design)
    law <- function(w, at) unlist(bt_r2_law(model, budget, quantity = "coefficient", weights = w)(at)[c("density", "below")])
    if (contrast == "treatment") {
      # Each coefficient has a share for its own variance in the rows of the data.
      if (kernel == "exact") next
      size <- sqrt(diag(.r2_basis(design, "g", NULL, kernel)$moment))
      each <- vapply(1:3, function(j) law(stats::setNames(1, design$ids[2 + j]), c(.2, 1) / size[j]) / rep(c(size[j], 1), each = 2L), numeric(4))
      expect_equal(each, each[, c(1, 1, 1)])
      next
    }
    levels <- vapply(beta[3:5], function(id) values[[id]], numeric(50)) %*% t(design$contrasts$g)
    expect_equal(rowMeans(levels^2), values[[budget$leaves$amount[2L]]])
    # All levels and all differences of two levels have the same prior.
    laws <- function(weights) apply(weights, 1L, function(w) law(stats::setNames(w, design$ids[3:5]), c(.2, 1)))
    C <- design$contrasts$g
    for (law in list(laws(C), laws(C[c(1, 1, 2, 4), ] - C[c(2, 4, 3, 3), ]))) expect_equal(law, law[, c(1, 1, 1, 1)])
  }
})

test_that("a fixed total fixes the quantities of some configurations", {
  point <- function(x) prior("point", list(x))
  for (action in c("remove", "redistribute")) for (share in list(point(.3), prior("beta", list(1, 1)))) {
    r2 <- prior_R2(total = point(.4), share = share, gate_action = action, inclusion = .5)
    case <- budget_model(r2, terms = c(x = .5, f = .5))
    leaves <- case$budget$leaves
    states <- as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), 5)))
    colnames(states) <- leaves$id
    set.seed(3)
    # The values of every quantity under the prior in every configuration
    prior <- case$model
    draws <- lapply(seq_len(nrow(states)), function(i) {
      x <- vapply(names(prior$priors), function(id) if (id == "sigma") rep(1, 5) else bt_rng(prior$priors[[id]], 5), numeric(5))
      for (id in colnames(states)[!states[i, ]]) x[, prior$groups[colnames(x)] %in% id | colnames(x) == id] <- 0
      values <- bt_program_values(case$program, x, case$design)
      variance <- vapply(leaves$amount, function(id) values[[id]], numeric(5)) * rep(states[i, ], each = 5)
      list(variance = variance, b = values[[case$coefficients[2]]], b2 = values[[case$coefficients[3]]])
    })
    fixed <- function(f) vapply(draws, function(d) { v <- abs(f(d)); diff(range(v)) < 1e-10 }, NA)
    atoms <- function(...) bt_r2_atoms(case$model, case$budget, states, ...)
    for (i in list(1L, 3L, 4L, c(1L, 4L), 1:5)) {
      expect_identical(unname(atoms(i)), fixed(function(d) rowSums(d$variance[, i, drop = FALSE]) / (1 + rowSums(d$variance))))
    }
    expect_identical(unname(atoms(4L, "sd")), fixed(function(d) d$variance[, 4]))
    # A level that has a varying part of the leaf is fixed only at zero.
    expect_identical(unname(atoms(4L, "sd", shares = list(point(.5)))), unname(atoms(4L, "sd")))
    expect_identical(unname(atoms(4L, "sd", shares = list(prior("beta", list(1, 2))))), unname(!states[, 4]))
    weights <- stats::setNames(1, case$design$ids[2])
    expect_identical(unname(atoms(quantity = "coefficient", weights = weights)), fixed(function(d) d$b))
    weights <- stats::setNames(1, case$design$ids[3])
    expect_identical(unname(atoms(quantity = "coefficient", weights = weights)), fixed(function(d) d$b2))
    weights <- stats::setNames(c(1, -1), case$design$ids[2:3])
    expect_identical(unname(atoms(quantity = "coefficient", weights = weights)), fixed(function(d) d$b) & fixed(function(d) d$b2))
  }
  case <- budget_model(prior_R2(inclusion = .5), terms = c(x = .5, f = .5))
  states <- rbind(TRUE, c(FALSE, rep(TRUE, 4)))
  colnames(states) <- case$budget$leaves$id
  expect_identical(unname(bt_r2_atoms(case$model, case$budget, states, 1L)), c(FALSE, TRUE))
  # The intercept has a prior of its own.
  weights <- stats::setNames(c(1, 1), case$design$ids[1:2])
  expect_error(bt_r2_atoms(case$model, case$budget, states, quantity = "coefficient", weights = weights), "not in the budget", class = "BayesTools_r2_unavailable")
})

test_that("under redistribution every configuration has the prior of its own model", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  blocks <- list(g = c("random_intercept", "x"), h = "x")
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(inclusion = .5, gate_action = "redistribute", share = prior("beta", list(2, 3)),
                                  concentration = c(x = 1, z = 2, random_intercept = .7)), design, c(x = .5, z = .5), blocks)
  leaves <- budget$leaves
  states <- as.matrix(expand.grid(stats::setNames(rep(list(0:1), 5), leaves$label)))
  value <- c(budgetTotal = .6, amount1 = .5, amount2 = 1.1, amount3 = .8, fixedShare1 = .3, weight1x1 = .35)
  for (i in seq_len(nrow(states))) {
    on <- states[i, ]
    draws <- t(c(value, stats::setNames(c(1, on[c("x", "z")]), design$ids), stats::setNames(on[3:5], leaves$id[3:5])))
    values <- bt_program_values(p, draws, design)
    amount <- stats::setNames(vapply(leaves$amount, function(id) values[[id]], 0) * on, leaves$label)
    # The Dirichlet law of the included units, the split of x when it has two
    # parts, and the weights of its random slopes when both blocks have them
    x <- on[["x"]] + on[["sd(x | g)"]] + on[["sd(x | h)"]] > 0
    unit <- c(.5 * x, 1.1 * on[["z"]], .8 * on[["sd(1 | g)"]])
    slopes <- c(.35, .65) * on[c("sd(x | g)", "sd(x | h)")]
    fixed <- if (!on[["x"]]) 0 else if (sum(slopes) > 0) .3 else 1
    expected <- c(unit[1] * fixed, unit[2:3], unit[1] * (1 - fixed) * unname(slopes) / max(sum(slopes), 1e-9))
    expect_equal(unname(amount[c("x", "z", "sd(1 | g)", "sd(x | g)", "sd(x | h)")]), if (any(on > 0)) 1.5 * expected / sum(unit) else numeric(5))
  }
})

test_that("terms have their own fixed shares and blocks their own weights", {
  expect_error(prior_R2(share = list(prior("beta", list(1, 1)))), "by its term", class = "BayesTools_law_error")
  expect_error(prior_R2(weights = 0), "at least 0.01", class = "BayesTools_law_error")
  expect_error(prior_R2(weights = 2, kernel = "normal"), "instead of 'weights'", class = "BayesTools_law_error")
  compile <- function(...) {
    set.seed(1)
    design <- bt_design(~ x + z + w, data.frame(x = stats::rnorm(20), z = stats::rnorm(20), w = stats::rnorm(20)))
    p <- bt_program()
    list(budget = bt_r2_budget(p, prior_R2(...), design, c(x = 1, z = 1, w = 1), list(g = c("random_intercept", "x"), h = c("x", "z"))),
         program = p, design = design)
  }
  expect_error(compile(share = list(w = prior("beta", list(2, 1)))), "both a fixed effect and random slopes", class = "BayesTools_r2_error")
  expect_error(compile(weights = c(g = 2)), "every random-effect block: g, h", class = "BayesTools_r2_error")
  # When a block closes, the other one has the whole random part of its term.
  slope <- bt_design(~ x, data.frame(x = c(-1, 0, 1)))
  for (closed in c("sd(x | g)", "x")) {
    budget <- bt_r2_budget(bt_program(), prior_R2(share = list(x = prior("beta", list(6, 2))), weights = c(g = 5, h = 1), gate_action = "redistribute",
                                                  inclusion = stats::setNames(list(0), closed)),
                           slope, c(x = as.numeric(closed != "x")), list(g = "x", h = "x"))
    shares <- bt_with_seed(1, colMeans(.r2_share_draws(budget, NULL, 1e5)))
    expect_lt(max(abs(shares - if (closed == "x") c(0, 5, 1) / 6 else c(3, 0, 1) / 4)), .004)
  }
  # A uniform share is a Beta(1, 1) share, also for the random part.
  for (law in list(prior("uniform", list(.2, .7)), prior("normal", list(.3, .2), list(0, 1)))) {
    expect_equal(bt_law_probability(.complement_law(law), c(.4, .6))$below, bt_law_probability(law, c(.6, .4))$above)
  }
  case <- compile(share = list(x = prior("beta", list(6, 2))), weights = c(h = 1, g = 4))
  leaves <- case$budget$leaves
  # x has a quarter of the variance, 6/8 of it in the fixed effect. The blocks
  # divide the remainder 4:1. The uniform prior of z stays.
  expected <- c(x = 6/8, z = 1/2, w = 1, "sd(1 | g)" = 1, "sd(x | g)" = 2/8 * 4/5, "sd(x | h)" = 2/8 / 5, "sd(z | h)" = 1/2) / 4
  n <- 1e5
  draws <- vapply(case$program$priors, bt_rng, numeric(n), n = n)
  draws <- cbind(draws, matrix(1, n, length(case$design$ids), dimnames = list(NULL, case$design$ids)))
  values <- bt_program_values(case$program, draws, case$design)
  shares <- list(program = vapply(leaves$share, function(id) rep_len(values[[id]], n), numeric(n)), draws = .r2_share_draws(case$budget, NULL, n))
  for (x in shares) expect_lt(max(abs(colMeans(x) - expected[leaves$label]) / apply(x, 2, stats::sd)) * sqrt(n), 4.5)
  # The independent Beta laws of the leaf sd(x | g)
  own <- case$budget$shares[[which(leaves$label == "sd(x | g)")]]
  expect_equal(lapply(own, function(law) unname(unlist(law$parameters))), list(c(2, 6), c(4, 1)))
})

test_that("a coordinate that never moves is found on its sampling scale", {
  skip_if_not_installed("rjags")
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1)))
  model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 1), list(mu = prior("normal", list(0, 1)), share = prior("beta", list(.3, .3))))
  fit <- bt_fit(model, chains = 2, sample = 200, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  frozen <- function(nodes) {
    execution <- fit$execution
    execution$chains <- lapply(execution$chains, function(chain) { chain[, nodes] <- .4; chain })
    bt_frozen(.bind_fit(fit$model, execution, 1L))
  }
  expect_length(bt_frozen(fit), 0)
  expect_identical(frozen(model$bindings[["mu"]]), "mu")
  expect_length(frozen(model$bindings[["share"]]), 0)
  expect_identical(frozen(model$logit_nodes[["share"]]), "share")
})

test_that("tiny coordinates and shares are not zeros", {
  design <- bt_design(~ x + z, data.frame(x = c(-1, 1, -1, 1), z = c(-1, -1, 1, 1)), scale = FALSE)
  p <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(concentration = .25, inclusion = .5, gate_action = "redistribute"), design, c(x = .5, z = .5))
  coefficients <- c(bt_r2_coefficients(p, budget, "x"), bt_r2_coefficients(p, budget, "z"))
  env <- list2env(list(coefficient2 = c(1e-9, 1, 0, 0), coefficient3 = c(1, 0, 1, 0), budgetTotal = .5, amount1 = c(1, 1e-20, 1, 1), amount2 = 1),
                  parent = baseenv())
  # The comparison of JAGS has this tolerance.
  env$equals <- function(x, y) as.numeric(abs(x - y) <= 16 * .Machine$double.eps)
  for (id in names(p$expressions)) env[[id]] <- eval(p$expressions[[id]], env)
  expect_equal(unname(vapply(coefficients, function(id) env[[id]], numeric(4))), cbind(c(sqrt(.5), 1, 0, 0), c(sqrt(.5), 0, 1, 0)))
})

test_that("dilution counts a term once, with its fixed or its random effects", {
  # x and f are terms of the regression. The intercepts of g and h are not.
  half <- list(x = .5, "sd(x | g)" = .5, "sd(1 | h)" = .3)
  weights <- function(r2, terms) {
    case <- budget_model(r2, terms = terms)
    joint <- case$model$gate_prior
    states <- as.matrix(expand.grid(stats::setNames(rep(list(0:1), length(joint$gates)), joint$gates)))
    X <- case$design$matrix
    X <- sweep(X[, -1], 2, colMeans(X[, -1]))
    size <- function(j) determinant(crossprod(X[, j, drop = FALSE]))$modulus[[1]]
    list(p = bt_gate_probability(joint, states), states = states, correlated = exp(size(1:3) - size(1) - size(2:3)))
  }
  for (kernel in c("exact", "normal")) {
    out <- weights(prior_R2(inclusion = c(half, list(f = .5)), dilution = 1, kernel = kernel), c(x = .5, f = .5))
    leaf <- function(label) out$states[, label] == 1
    x <- leaf("x") | leaf("randomGate2")
    expected <- ifelse(leaf("randomGate3"), .3, .7) * ifelse(x & leaf("f"), out$correlated, 1)
    expect_equal(unname(out$p), expected / sum(expected))
  }
  # The random slope of x opens the group of x like its fixed effect.
  data <- data.frame(x = 1:8, z = c(2, 1, 4, 3, 6, 5, 8, 2))
  design <- bt_design(~ x + I(x^2) + z, data)
  labels <- c("x", "I(x^2)", "z", "sd(x | g)")
  p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
  budget <- bt_r2_budget(p, prior_R2(inclusion = stats::setNames(rep(list(.5), 4), labels), dilution = 1), design,
                         stats::setNames(rep(.5, 3), labels[1:3]), list(g = "x"))
  gates <- budget$leaves$id[match(labels, budget$leaves$label)]
  model <- list(gates = stats::setNames(as.list(gates), gates), inclusion = stats::setNames(rep(.5, 4), gates), design = design)
  states <- as.matrix(expand.grid(stats::setNames(rep(list(0:1), 4), gates)))
  value <- bt_gate_probability(bt_r2_gate_prior(model, budget), states)
  linear <- states[, 1] | states[, 4]
  overlap <- ifelse(linear, stats::cor(data$x, data$z)^2, ifelse(states[, 2] == 1, stats::cor(data$x^2, data$z)^2, 0))
  # Both terms of x form one group.
  both <- linear & states[, 2] == 1
  overlap[both] <- summary(stats::lm(z ~ x + I(x^2), data))$r.squared
  expected <- 1 - overlap * states[, 3]
  expect_equal(value, unname(expected / sum(expected)))
  # A total gate, a shared rate and frequencies of the rows. The compulsory term z is always included.
  data$count <- c(1, 3, 2, 1, 2, 4, 1, 2)
  design <- bt_design(~ x + I(x^2) + z, data, weights = data$count)
  p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
  shared <- prior_R2(inclusion = prior("beta", list(2, 1)), total_inclusion = .6, dilution = 1)
  budget <- bt_r2_budget(p, shared, design, c(x = 2/3, "I(x^2)" = 2/3, z = 1))
  gates <- c(budget$leaves$id[1:2], budget$total)
  model <- list(gates = stats::setNames(as.list(gates), gates), inclusion = stats::setNames(c(2/3, 2/3, .6), gates), design = design)
  states <- as.matrix(expand.grid(stats::setNames(rep(list(0:1), 3), gates)))
  r2 <- function(formula) summary(stats::lm(formula, data, weights = count))$r.squared
  weight <- 1 - c(0, r2(z ~ x), r2(z ~ I(x^2)), r2(z ~ x + I(x^2)))
  mass <- beta(2 + c(0, 1, 1, 2), 1 + c(2, 1, 1, 0)) * weight
  expect_equal(bt_gate_probability(bt_r2_gate_prior(model, budget, data$count), states), c(.4, 0, 0, 0, .6 * mass / sum(mass)))
  # Weights with a sum of one have the same model space.
  expect_equal(bt_gate_probability(bt_r2_gate_prior(model, budget, data$count / 16), states),
               bt_gate_probability(bt_r2_gate_prior(model, budget, data$count), states))
  for (w in list(c(5, 1), rep(-1, 8), numeric(), rep(0, 8), rep(NA_real_, 8))) {
    expect_error(bt_r2_gate_prior(model, budget, w), "nonnegative weight for every row", class = "BayesTools_r2_error")
    expect_error(bt_r2_budget(p, shared, design, c(x = 1), weights = w), "nonnegative weight for every row", class = "BayesTools_r2_error")
  }
  expect_equal(bt_gate_probability(bt_r2_gate_prior(model, budget, stats::ts(data$count)), states),
               bt_gate_probability(bt_r2_gate_prior(model, budget, data$count), states))
  # Weights of seconds since 1970
  seconds <- function(formula) {
    data <- data.frame(x = 1704067200 + 0:59)
    design <- bt_design(formula, data, scale = FALSE, center = FALSE)
    terms <- stats::setNames(c(.5, .5), unique(design$terms)[-1])
    budget <- bt_r2_budget(bt_program(list(sigma = prior("lognormal", list(0, 1)))), prior_R2(inclusion = .5, dilution = 1), design, terms)
    model <- list(gates = stats::setNames(as.list(names(terms)), names(terms)), inclusion = terms, design = design)
    states <- as.matrix(expand.grid(stats::setNames(list(0:1, 0:1), names(terms))))
    bt_gate_probability(bt_r2_gate_prior(model, budget, rep(1:3, 20)), states)
  }
  expect_equal(seconds(~ x + poly(x, 2)), c(1, 1, 1, 0) / 3)
  expect_equal(seconds(~ x + I(x - 1704067200)), c(1, 1, 1, 0) / 3)
  # The only model with an open total cannot have dependent terms.
  compulsory <- function(formula, ...) {
    design <- bt_design(formula, data)
    terms <- setdiff(unique(design$terms), "intercept")
    budget <- bt_r2_budget(bt_program(list(sigma = prior("lognormal", list(0, 1)))), prior_R2(inclusion = 1, total_inclusion = .6, ...),
                           design, stats::setNames(rep(1, length(terms)), terms))
    model <- list(gates = stats::setNames(list(budget$total), budget$total), inclusion = stats::setNames(.6, budget$total), design = design)
    unname(bt_gate_inclusion(bt_r2_gate_prior(model, budget)))
  }
  expect_error(compulsory(~ x + poly(x, 2), dilution = 1), "No configuration is admissible", class = "BayesTools_gate_prior_error")
  expect_equal(c(compulsory(~ x + poly(x, 2)), compulsory(~ x + I(x^2) + z, dilution = 1)), c(.6, .6))
  # Dilution does not cover gates outside of the budget.
  design <- bt_design(~ x + I(x^2) + z, data)
  outside <- function(r2, terms, gates) {
    budget <- bt_r2_budget(bt_program(list(sigma = prior("lognormal", list(0, 1)))), r2, design, terms)
    if (!is.null(r2$total_inclusion)) gates[[budget$total]] <- .6
    model <- list(gates = stats::setNames(as.list(names(gates)), names(gates)), inclusion = gates, design = design)
    bt_r2_gate_prior(model, budget)
  }
  included <- c("I(x^2)" = 1, z = 1)
  for (total in list(NULL, .6)) {
    expect_error(outside(prior_R2(inclusion = 1, total_inclusion = total, dilution = 1), included, c(x = .5)), "in the R-squared prior",
                 class = "BayesTools_r2_unavailable")
    expect_false("x" %in% outside(prior_R2(inclusion = 1, total_inclusion = total), included, c(x = .5))$gates)
  }
  # The same holds when the concentrations name its term.
  concentration <- c("I(x^2)" = 1, z = 1, x = 1)
  optional <- c("I(x^2)" = .5, z = .5)
  expect_error(outside(prior_R2(inclusion = .5, concentration = concentration, dilution = 1), optional, c(x = .5, optional)), "in the R-squared prior",
               class = "BayesTools_r2_unavailable")
  # Every model includes x with a prior of its own, also next to its random effects.
  overlap <- stats::cor(stats::resid(stats::lm(I(x^2) ~ x, data)), stats::resid(stats::lm(z ~ x, data)))^2
  joint <- outside(prior_R2(inclusion = .5, concentration = concentration, dilution = 1), optional, optional)
  expect_equal(bt_gate_probability(joint, cbind("I(x^2)" = 1, z = 1)), (1 - overlap) / (4 - overlap))
  budget <- bt_r2_budget(bt_program(list(sigma = prior("lognormal", list(0, 1)))), prior_R2(inclusion = .5, dilution = 1), design, optional, list(g = "x"))
  gates <- budget$leaves$id
  model <- list(gates = stats::setNames(as.list(gates), gates), inclusion = stats::setNames(rep(.5, 3), gates), design = design)
  states <- cbind(1, 1, 0:1)
  colnames(states) <- gates
  expect_equal(bt_gate_probability(bt_r2_gate_prior(model, budget), states), rep((1 - overlap) / (4 - overlap) / 2, 2))
  # A compulsory part makes the term compulsory, so that no weight remains.
  out <- weights(prior_R2(inclusion = list("sd(x | g)" = .5), dilution = 1), c(x = 1, f = 1))
  expect_equal(unname(out$p), c(.5, .5))
})

test_that("realized shares describe the parts of a budget that can be present", {
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)), scale = FALSE)
  realize <- function(...) {
    p <- bt_program()
    budget <- bt_r2_budget(p, prior_R2(...), design, c(x = 1), list(g = "x", h = "x"))
    set.seed(5)
    draws <- vapply(p$priors, bt_rng, numeric(8), n = 8)
    events <- draws[, names(p$events), drop = FALSE] > 0
    events[] <- stats::runif(length(events)) < .5
    draws[, colnames(events)] <- draws[, colnames(events)] * events
    result <- function(i) bt_r2_draws(budget, bt_program_values(p, draws[i, , drop = FALSE]), events[i, , drop = FALSE])
    all <- result(1:8)
    # A single draw gives the row of all draws.
    for (i in 1:8) expect_equal(result(i), lapply(all, function(x) if (is.matrix(x)) x[i, , drop = FALSE] else x[i]))
    all
  }
  for (action in c("remove", "redistribute")) {
    out <- realize(inclusion = list("sd(x | g)" = .5, "sd(x | h)" = .5), gate_action = action)
    expect_identical(colnames(out$weights), c("x: g", "x: h"))
    expect_equal(rowSums(out$weights), ifelse(rowSums(out$variance[, -1]) > 0, 1, NA))
    expect_equal(out$fixed_share[, "x"], out$variance[, 1] / rowSums(out$variance))
  }
  # Without a second random part, or without either part
  out <- realize(inclusion = list("sd(x | h)" = 0))
  expect_null(out$weights)
  expect_true(all(out$fixed_share < 1))
  out <- realize(inclusion = list("sd(x | g)" = 0, "sd(x | h)" = 0))
  expect_null(out$fixed_share)
  out <- realize(share = prior("point", list(1)))
  expect_null(out$weights)
  expect_null(out$fixed_share)
  expect_identical(unname(out$included[, "x"]), rep(TRUE, 8))
})

test_that("a budget refuses what it cannot represent", {
  data <- data.frame(x = c(-1, 0, 1, 2), z = c(-2, 0, 2, 4), one = 1)
  design <- bt_design(~ x + z, data, scale = FALSE)
  budget <- function(r2 = prior_R2(), terms = c(x = 1, z = 1), ...) bt_r2_budget(bt_program(), r2, design, terms, ...)
  bad <- "BayesTools_r2_error"
  none <- "BayesTools_r2_unavailable"
  expect_error(budget(terms = c(w = 1)), "each term of the design", class = bad)
  expect_error(budget(prior_R2(concentration = c(x = 1))), "every variance unit", class = bad)
  expect_error(budget(prior_R2(inclusion = list(w = .5))), "Its terms are x, z.", class = bad)
  expect_error(budget(blocks = list(g = c(x = 1.5))), "units of each", class = bad)
  expect_error(prior_R2(kernel = "normal", share = prior("beta", list(1, 1))), "instead of 'share'", class = "BayesTools_invalid_law")
  expect_error(budget(prior_R2(kernel = "normal", concentration = c(x = 1, z = 1, w = 1))), "exact term kernel", class = none)
  expect_error(budget(terms = numeric()), "No terms", class = bad)
  case <- budget_model(prior_R2(), terms = c(x = 1, f = 0))
  law <- function(...) bt_r2_law(case$model, case$budget, ...)
  ids <- case$design$ids
  expect_error(law(2L), "excluded", class = none)
  expect_error(law(quantity = "coefficient", weights = stats::setNames(1, ids[3])), "excluded", class = none)
  expect_error(law(quantity = "coefficient", weights = stats::setNames(c(1, 1), ids[2:3])), "no common share", class = none)
  expect_error(law(quantity = "coefficient", weights = c(w = 1)), "no common share", class = none)
  expect_error(law(c(1L, 3L)), "one term or the whole", class = none)
  expect_equal(bt_gate_mean(prior("beta", list(2, 6))), .25, tolerance = 1e-6)
  truncated <- prior("beta", list(2, 6), list(.1, .4))
  density <- function(p) stats::dbeta(p, 2, 6)
  expect_equal(bt_gate_mean(truncated), stats::integrate(function(p) p * density(p), .1, .4, rel.tol = 1e-10)$value /
                 stats::integrate(density, .1, .4, rel.tol = 1e-10)$value, tolerance = 1e-9)
  expect_error(bt_gate_mean(2), class = "BayesTools_invalid_law")
})

test_that("the SDs of a block share the variance of its leaf", {
  set.seed(1)
  design <- bt_design(~ x, data.frame(x = stats::rnorm(20)))
  moments <- c(.4, .3, .5)
  compile <- function(kernel, size, owner) {
    p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
    budget <- bt_r2_budget(p, prior_R2(kernel = kernel, concentration = .5), design, c(x = 1), list(g = c(f = size)))
    list(program = p, budget = budget, sds = bt_r2_sds(p, budget, "f", "g", moments, owner, scale = "sigma"))
  }
  at <- c(.2, .6, 1.5)
  n <- 1e5
  for (kernel in c("exact", "normal")) for (owner in list(c("a", "b", "c"), c("a", "a", "b"), c("a", "a", "a"))) {
    size <- length(unique(owner))
    case <- compile(kernel, size, owner)
    out <- case$sds
    expect_equal(out$scale, 1 / sqrt(as.vector(rowsum(moments, owner)[owner, ])))
    expect_identical(duplicated(out$sd), duplicated(owner))
    expect_length(out$shares, as.integer(size > 1))
    model <- list(priors = case$program$priors)
    x <- vapply(names(model$priors), function(id) if (id == "sigma") rep(2, n) else bt_rng(model$priors[[id]], n), numeric(n))
    values <- bt_program_values(case$program, x, design)
    expect_equal(values[[out$sd[1]]], 2 * values[[out$relative[1]]])
    # The variances of all SDs, times their mean squares, add up to the leaf.
    first <- !duplicated(owner)
    total <- Reduce(`+`, Map(function(node, scale) (values[[node]] / scale)^2, out$relative[first], out$scale[first]))
    expect_equal(total, values[[case$budget$leaves$variance[out$leaf]]])
    # One share of the R-squared has the Beta law of its concentrations.
    if (kernel == "normal") {
      share <- (values[[out$relative[3]]] / out$scale[3])^2 / (values[[case$budget$leaves$variance[1]]] + total)
      expect_lt(max(abs(vapply(c(.1, .3, .7), function(q) mean(share < q), 0) - stats::pbeta(c(.1, .3, .7), .5, .5 * size))), 4 * sqrt(.25 / n))
    }
  }
  expect_error(compile("normal", 2, c("a", "b", "c")), "has 2 SDs", class = "BayesTools_r2_error")
  expect_error(compile("normal", 3, c("a", NA, "c")), "mean square", class = "BayesTools_r2_error")
  # A contrast can be zero in the data, but not all contrasts of an SD.
  moments <- c(0, .3, .5)
  expect_equal(compile("exact", 2, c("a", "a", "b"))$sds$scale, 1 / sqrt(c(.3, .3, .5)))
  expect_error(compile("exact", 3, c("a", "b", "c")), "only columns of zeros", class = "BayesTools_r2_error")
})

test_that("a lower bound of R-squared can leave a gap in the values of a coefficient", {
  bounded <- prior("uniform", list(.2, .25))
  half    <- prior("point", list(.5))
  gap <- function(inclusion, total = bounded, share = half, action = "redistribute", ...) {
    inclusion <- utils::modifyList(list("sd(x | g)" = 0, "sd(1 | g)" = 0, "sd(1 | h)" = 0), inclusion)
    case <- budget_model(prior_R2(total = total, share = share, gate_action = action, inclusion = inclusion, concentration = 1, ...), terms = c(x = .5, f = 0))
    law  <- bt_with_seed(1, bt_r2_law(case$model, case$budget, quantity = "coefficient", conditional = TRUE,
                                      weights = stats::setNames(1, case$design$ids[2L]), draws = 5000L))
    # Simulated coefficients of a law without a gap are close to zero.
    set.seed(1)
    values <- budget_draws(case, 2e4)$values[[case$coefficients[2L]]]
    expect_identical(min(abs(values[values != 0])) > .1, attr(law, "gap"))
    attr(law, "gap")
  }
  expect_true(gap(list()))
  expect_true(gap(list("sd(x | g)" = 1)))
  expect_true(gap(list("sd(x | g)" = .5)))
  # Another term or the random slope always has a share that can be close to one.
  expect_false(gap(list("sd(1 | g)" = 1)))
  expect_false(gap(list("sd(1 | h)" = 1)))
  expect_false(gap(list("sd(x | g)" = 1), share = prior("beta", list(1, 1))))
  expect_false(gap(list(), action = "remove"))
  expect_false(gap(list(), total = prior("beta", list(1, 2))))
  # A total concentration that is not exact in binary leaves no share to other terms.
  p      <- bt_program()
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
  budget <- bt_r2_budget(p, prior_R2(total = bounded, concentration = 2/3), design, c(x = 1))
  law    <- bt_r2_law(list(priors = p$priors), budget, quantity = "coefficient", weights = stats::setNames(1, design$ids[2L]))
  expect_true(attr(law, "gap"))
  size   <- .55 / sqrt(budget$basis$x$moment[1L])
  expect_equal(law(size)$density, bt_r2_probability(bounded, .55, quantity = "coefficient")$density * .55 / size)
})

test_that("the open random parts of a term divide their share", {
  # One of two random slopes is closed, and the other one has all of their share.
  data   <- data.frame(x = c(-1, 0, 1, 2, 0, 1))
  p      <- bt_program()
  budget <- bt_r2_budget(p, prior_R2(share = prior("point", list(.5)), gate_action = "redistribute", inclusion = list("sd(x | g)" = 0)),
                         bt_design(~ x, data), c(x = 1), list(g = "x", h = "x"))
  set.seed(1)
  share <- .r2_share_draws(budget, NULL, 10L)
  expect_equal(unname(share[, ]), matrix(rep(c(.5, 0, .5), each = 10), 10))
})

test_that("a frozen coordinate with a mixture prior is found", {
  skip_if_not_installed("rjags")
  mixture <- function(...) bt_mixture(list(...))
  model <- bt_model("model { y ~ dnorm(a + b, 1) }", list(y = 1),
                    list(a = mixture(prior("normal", list(0, 1)), prior("normal", list(1, 1))),
                         b = mixture(prior("normal", list(0, 1)), prior("point", list(.4)))))
  fit <- bt_fit(model, chains = 2, sample = 200, burnin = 100, adapt = 100, seed = 1, silent = TRUE)
  expect_length(bt_frozen(fit), 0)
  frozen <- function(id, value, component = NULL) {
    execution <- fit$execution
    execution$chains <- lapply(execution$chains, function(chain) {
      chain[, model$bindings[[id]]] <- value
      if (length(component)) chain[, model$mixtures[[id]]$on] <- component
      chain
    })
    bt_frozen(.bind_fit(fit$model, execution, 1L))
  }
  expect_identical(frozen("a", .4), "a")
  # All draws at the point component are possible, but not those of the other one.
  expect_length(frozen("b", .4, 2L), 0)
  expect_identical(frozen("b", .4), "b")
  expect_identical(frozen("b", .3), "b")
})

test_that("the laws of a budget are marked only until they are bound to a model", {
  case <- budget_model(prior_R2(), random = FALSE)
  marked <- function(laws) vapply(laws, function(law) isTRUE(attr(law, "conditional", exact = TRUE)), NA)
  expect_true(any(marked(case$program$priors)))
  expect_false(any(marked(case$model$priors)))
  # laws under the IDs of coefficients
  design <- bt_design(~ x, data.frame(x = c(-1, 0, 1, 2)))
  laws <- list(mu_intercept = prior("normal", list(0, 1)), mu_x = structure(prior("normal", list(0, 1)), conditional = TRUE))
  for (expanded in c(TRUE, FALSE)) {
    model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = 1:4), laws, expanded = expanded)
    expect_false(any(marked(model$priors)))
  }
})
