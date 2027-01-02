test_that("a cumulative term shares the declared allocation and retains zero-total rows", {
  d <- data.frame(g = ordered(rep(c("low", "mid", "high"), 4L),
                              levels = c("low", "mid", "high")), x = 1:12)
  design <- bt_design(~ g * x, d, contrast = "cumulative")
  expect_equal(unname(design$contrasts$g), rbind(c(0,0), c(1,0), c(1,1)))
  total <- prior_ordered(prior("normal", list(0, 1)), allocation = list(alpha = c(2, 1)), id = "shared")
  laws <- list(intercept = prior("point", list(0)), g = total, "g:x" = total,
               x = prior_regularized("ridge", .5))
  nulls <- list(g = prior("point", list(0)))
  set.seed(319)
  source <- bt_structured_rng(design, laws, 12000L, nulls)
  draws <- as.matrix(source)
  share <- draws[, "ordered_share_1[1]"]
  expect_lt(abs(mean(share) - 2/3), 5 * sqrt(1/18/length(share)))
  expect_lt(max(abs(share + draws[, "ordered_share_1[2]"] - 1)), 1e-12)
  expect_equal(length(grep("^ordered_share_", colnames(draws))), 2L)
  for (term in c("g", "g:x")) {
    block <- draws[, design$ids[design$terms == term]]
    expect_lt(max(abs(block[, 1L] - rowSums(block) * share)), 1e-12)
  }
  off <- bt_sample_masks(bt_samples(source, "mu_g[1]"))$atom[, 1L]
  expect_true(any(off) && any(!off))
  expect_true(all(share[off] > 0 & share[off] < 1))
  expect_true(all(draws[off, "mu_g[1]"] == 0))
})

test_that("learned ridge, grouped lasso and regularized horseshoe obey their conditional laws", {
  data <- data.frame(x = 1:9, g = factor(rep(letters[1:3], 3)))
  d <- bt_design(~g+x, data)
  set.seed(419)
  for (family in c("ridge","lasso","horseshoe")) {
    group <- prior_regularized(family, prior("normal", list(0,.5), list(0,Inf)),
                               slab_scale = if (family == "horseshoe") 1)
    draws <- as.matrix(bt_structured_rng(d, list(shrink = group), 20000L))
    global <- grep("^regularization_scale", colnames(draws))
    expect_length(global, 1L)
    scale <- draws[, global]
    expect_true(all(scale > 0))
    local <- grep("^regularization_local", colnames(draws))
    if (family == "ridge") expect_length(local, 0L)
    if (family == "lasso") {
      expect_length(local, 2L)
      expect_lt(abs(mean(draws[, local[1L]]) - 3), .1)
      expect_lt(abs(mean(draws[, local[2L]]) - 2), .1)
      scale <- scale * sqrt(draws[, local[1L]])
    }
    if (family == "horseshoe") {
      slab <- grep("^regularization_slab", colnames(draws))
      expect_length(slab, 1L)
      expect_length(local, 2L)
      product <- scale * draws[, local[1L]]
      scale <- product / sqrt(1 + product^2 / draws[, slab])
    }
    errors <- draws[, c("mu_g[1]", "mu_g[2]")] / scale
    expect_lt(max(abs(colMeans(errors))), .04)
    expect_lt(max(abs(stats::cov(errors) - diag(2))), .06)
  }
})

test_that("ordered and shrinkage assumptions are explicit", {
  law <- prior("normal", list(0,1))
  d <- bt_design(~g, data.frame(g = factor(letters[1:3])), contrast = "cumulative_levels")
  fixed <- prior_ordered(prior("point", list(-2)), c(.25,0,.75), contrast = "cumulative_levels")
  x <- bt_structured_rng(d, list(g = fixed), 5L)
  expect_equal(as.numeric(as.matrix(x)[1, d$ids[-1L]]), c(-.5, 0, -1.5))
  expect_equal(as.numeric(d$matrix[, -1L] %*% as.matrix(x)[1, d$ids[-1L]]), c(-.5,-.5,-2))
  expect_error(prior_ordered(law, c(.6,.5)), class = "BayesTools_structured_law_error")
  expect_error(prior_regularized("ridge", law), class = "BayesTools_structured_law_error")
  expect_error(prior_regularized("lasso", .1, slab_scale = 1), class = "BayesTools_structured_law_error")
  expect_error(bt_structured_rng(d, list(g = prior_ordered(law)), 10L), "matching cumulative")
  expect_error(bt_structured_rng(d, list(g = fixed, z = law), 2L), "design coordinates")
  expect_error(bt_expand_priors(d, list(g = fixed, z = prior_regularized("ridge", .1, terms = "g"))),
               "multiple prior owners")
})

test_that("the fitted ordered total equals the last level and is separate from its allocation", {
  d <- bt_design(~g, data.frame(g = factor(rep(letters[1:3], 4))), contrast = "cumulative")
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = rep(c(0, .1, .2), 4)), priors = list(intercept = prior("normal", list(0, 1)),
      g = prior_ordered(prior("normal", list(0, .25)))), nulls = list(g = prior("point", list(0))))
  fit <- bt_fit(spec, chains = 2L, sample = 500L, burnin = 150L, adapt = 3000L, seed = 49L)
  levels <- bt_structured_draws(fit, "g", "levels")
  totals <- bt_structured_draws(fit, "g", "total")
  shares <- bt_structured_draws(fit, "g", "allocation")
  expect_error(bt_structured_draws(fit, "g", "sd"), class = "BayesTools_structured_law_error")
  expect_true(all(levels[, 1L] == 0))
  expect_lt(max(abs(levels[, 3L] - totals[, 1L])), 1e-12)
  expect_lt(max(abs(levels[, 2L] - totals[, 1L] * shares[, 1L])), 1e-12)
  expect_lt(max(abs(rowSums(shares) - 1)), 1e-12)
  expect_equal(nrow(bt_structured_draws(fit, "g", conditional = TRUE)), sum(fit$events[, "g"]))
  expect_true(all(totals[!fit$events[, "g"], 1L] == 0))
  mask <- bt_sample_masks(bt_samples(fit$population))$atom
  expect_identical(mask[, "ordered_total[1]"], !fit$events[, "g"])
  expect_false(any(mask[, "ordered_share_1[1]"]))
})

test_that("a nonzero ordered point total stays exactly atomic after random splitting", {
  d <- bt_design(~g, data.frame(g = factor(rep(letters[1:3], 3))), contrast = "cumulative")
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = rep(c(0, .1, .2), 3)), priors = list(intercept = prior("point", list(0)),
      g = prior_ordered(prior("point", list(.3)))))
  fit <- bt_fit(spec, chains = 2L, sample = 100L, burnin = 100L, adapt = 3000L, seed = 49L)
  result <- bt_project(fit, d$matrix[1:3, , drop = FALSE])
  expect_true(all(result$atom[, 1L]))
  expect_false(any(result$atom[, 2L]))
  expect_true(all(result$atom[, 3L]))
  expect_true(all(result$values[, 3L] == .3))
})

test_that("a complete ordered contrast inherits its total's bounded support", {
  d <- bt_design(~g, data.frame(g = factor(letters[1:3])), contrast = "cumulative")
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = c(0, .1, .2)), priors = list(intercept = prior("point", list(0)),
      g = prior_ordered(prior("normal", list(0, .5), list(.1, .8)))),
    nulls = list(g = prior("point", list(0))))
  w <- setNames(c(1, 1), d$ids[-1L])
  expect_equal(bt_continuous_support(spec, w), c(.1, .8))
  expect_equal(bt_continuous_support(spec, -w), c(-.8, -.1))
  expect_equal(bt_continuous_support(spec, w[1L]), c(0, .8))
})

test_that("a shared allocation is one simplex across terms", {
  d <- bt_design(~ g * x, data.frame(g = factor(rep(letters[1:3], 3)), x = 1:9),
                 contrast = "cumulative")
  fixed <- prior("point", list(0))
  ordered <- prior_ordered(prior("point", list(.3)), id = "shared")
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
    list(y = rep(c(0,.1,.2),3)), priors = list(intercept = fixed, g = ordered,
      x = fixed, "g:x" = ordered))
  w <- setNames(c(1,0,0,1), d$ids[d$terms %in% c("g", "g:x")])
  expect_error(bt_continuous_support(spec, w), "no continuous component")
  expect_equal(bt_continuous_support(spec, w * c(1,1,1,2)), c(.3, .6))
  # delta + 2 * sigma * (1 - delta) with one share of both terms
  scaled <- ordered
  attr(scaled, "multiply_by") <- "sigma"
  mixed <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],pow(sigma,-2)) }",
    list(y = rep(c(0,.1,.2),3)), priors = list(intercept = fixed, g = ordered,
      x = fixed, "g:x" = scaled, sigma = prior("uniform", list(1, 2))))
  expect_equal(bt_continuous_support(mixed, w * c(1,1,1,2), at = .5, effects = TRUE), c(.3, 1.2))
  fit <- bt_fit(spec, chains = 2L, sample = 100L, burnin = 100L, adapt = 3000L, seed = 49L)
  result <- bt_project(fit, rbind(w))
  expect_true(all(result$atom))
  expect_true(all(result$values == .3))
})

test_that("one centered factor is enough for a multivariate prior of an interaction", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), o = factor(1:3), x = 1:3)
  expand <- function(law, contrast, formula = ~ f * h) {
    bt_expand_priors(bt_design(formula, d, contrast = contrast), list("f:h" = law))[["mu_f__xXx__h[1]"]]
  }
  bad <- "BayesTools_contrast_prior"
  treatment <- prior_factor("normal", list(0, .5), contrast = "treatment")
  mixture <- bt_mixture(list(prior("normal", list(0, .1)), prior("normal", list(0, 1))))
  for (other in c("treatment", "independent")) for (contrast in list(c(f = "meandif", h = other), c(f = other, h = "orthonormal"))) {
    centered <- intersect(contrast, c("meandif", "orthonormal"))
    for (law in list(treatment, prior("normal", list(0, .5)), prior("cauchy", list(0, .5)), mixture, prior("point", list(.2)))) {
      expect_error(expand(law, contrast), "multivariate prior", class = bad)
    }
    joint <- lapply(c("mnormal", "mt", "mcauchy"), function(distribution) {
      prior_factor(distribution, c(list(0, .5), if (distribution == "mt") 4), contrast = centered)
    })
    for (law in c(joint, list(prior("point", list(0)), prior_regularized("lasso", 1), prior_jeffreys("location")))) {
      expect_identical(expand(law, contrast), law)
    }
  }
  expect_identical(expand(treatment, "treatment"), treatment)
  ordered <- prior_ordered(prior("normal", list(0, 1)))
  expect_error(expand(ordered, c(f = "cumulative", h = "meandif")), "point at zero", class = bad)
  expect_identical(expand(prior("point", list(0)), c(f = "cumulative", h = "meandif")), prior("point", list(0)))
  expect_identical(expand(ordered, c(f = "cumulative", h = "treatment")), ordered)
  # The joint law of two centered factors can have the contrast of either one.
  for (contrast in c("meandif", "orthonormal")) {
    joint <- prior_factor("mnormal", list(0, .5), contrast = contrast)
    design <- bt_design(~ f:h, d, contrast = c(f = "meandif", h = "orthonormal"))
    model <- bt_regression(design, "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }", list(y = d$x), list(intercept = prior("normal", list(0, 1)), "f:h" = joint))
    expect_s3_class(model, "bt_model")
  }
})

test_that("the contrasts of a term decide between univariate and multivariate priors", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), x = 1:3)
  expand <- function(law, term, contrast) {
    bt_expand_priors(bt_design(~ f * h + f * x + h * x, d, contrast = contrast), stats::setNames(list(law), term))
  }
  bad <- "BayesTools_contrast_prior"
  univariate <- list(prior("normal", list(0, .5)), prior("normal", list(.2, .5)), prior("normal", list(0, .5), list(0, Inf)),
                     prior("t", list(0, .5, 4)), prior("cauchy", list(0, .5)), prior("laplace", list(0, .5)), prior("uniform", list(-1, 1)),
                     bt_mixture(list(prior("normal", list(0, .1)), prior("normal", list(0, 1)))))
  shared <- list(prior("point", list(0)), prior_jeffreys("location"), prior_regularized("lasso", 1))
  terms <- c("f", "h", "f:h", "f:x", "h:x")   # 'h' has two levels
  for (contrast in c("meandif", "orthonormal")) {
    multivariate <- list(prior_factor("mnormal", list(0, .5), contrast = contrast), prior_factor("mt", list(0, .5, 4), contrast = contrast),
                         prior_factor("mcauchy", list(0, .5), contrast = contrast))
    for (term in terms) {
      for (law in c(univariate, list(prior_factor("normal", list(0, .5), contrast = "treatment")))) {
        expect_error(expand(law, term, contrast), "multivariate prior", class = bad)
      }
      for (law in c(multivariate, shared)) expect_identical(unique(unname(expand(law, term, contrast))), list(law))
      for (other in c("treatment", "independent")) for (law in multivariate) {
        expect_error(expand(law, term, other), "univariate prior", class = bad)
      }
    }
  }
  for (contrast in c("treatment", "independent")) for (term in terms) for (law in c(univariate, shared)) {
    expect_identical(unique(unname(expand(law, term, contrast))), list(law))
  }
  # A prior of the same kind states another contrast than that of the model.
  expect_error(expand(prior_factor("mnormal", list(0, .5), contrast = "orthonormal"), "f:x", "meandif"), "orthonormal contrasts.*meandif for f", class = bad)
  expect_error(expand(prior_factor("normal", list(0, .5), contrast = "independent"), "f", "treatment"), "independent contrasts.*treatment for f", class = bad)
  # Numeric terms and coefficients named by their ID have no such rule.
  expect_named(expand(univariate[[3L]], "x", "meandif"), "mu_x")
  expect_named(expand(univariate[[5L]], "mu_f[1]", "meandif"), "mu_f[1]")
  expect_error(expand(prior("laplace", list(0, 1)), "f", "meandif"), "prior_regularized", class = bad)
})

test_that("models refuse term priors that do not fit the contrasts of their design", {
  d <- data.frame(f = factor(rep(c("a", "b", "c"), 2)), x = c(1, 3, 2, 5, 4, 7), y = 0)
  normal <- prior("normal", list(0, .5))
  joint <- prior_factor("mnormal", list(0, .5), contrast = "meandif")
  difference <- prior_factor("normal", list(.3, .5), contrast = "treatment")
  sd <- prior("normal", list(0, 1), list(0, Inf))
  code <- "for(i in 1:N){ y[i] ~ dnorm(eta[i], 1) }"
  bad <- "BayesTools_contrast_prior"
  design <- function(contrast, ...) bt_design(~ f, d, contrast = contrast, ...)
  fit <- function(law, contrast = "meandif", nulls = list()) bt_regression(design(contrast), code, list(y = d$y), list(intercept = normal, f = law), nulls)
  for (law in list(normal, prior("t", list(0, .5, 4)), prior("point", list(.2)))) expect_error(fit(law), "multivariate prior", class = bad)
  expect_error(fit(joint, nulls = list(f = normal)), "multivariate prior", class = bad)
  expect_error(fit(joint, "treatment"), "univariate prior", class = bad)
  expect_s3_class(fit(joint, nulls = list(f = prior("point", list(0)))), "bt_model")
  # a term whose name is also the ID of another coefficient
  d$mu_x <- d$f
  both <- function(law, null = NULL) {
    bt_regression(bt_design(~ x + mu_x, d), code, list(y = d$y), list(intercept = normal, x = normal, mu_x = law), if (is.null(null)) list() else list(mu_x = null))
  }
  expect_error(both(prior("t", list(0, .5, 4))), "multivariate prior", class = bad)
  expect_error(both(joint, normal), "multivariate prior", class = bad)
  expect_s3_class(both(joint), "bt_model")
  # a common scale and the scale of one component
  spread <- "for(i in 1:N){ y[i] ~ dnorm(eta[i], pow(spread[i], -2)) }"
  scaled <- function(law, contrast, component, null = NULL) {
    scale <- design(contrast, prefix = "s")
    ids <- scale$ids[-1L]
    laws <- c(list(intercept = normal, tau = sd), stats::setNames(rep(list(law), length(ids)), ids))
    nulls <- if (is.null(null)) list() else stats::setNames(rep(list(null), length(ids)), ids)
    root <- list(id = "tau", node = "spread", prefix = "tau:", design = scale, ids = ids, groups = paste0("tau:", scale$terms[-1L]))
    if (component) bt_regression(bt_design(~ 1, d), spread, list(y = d$y), laws, nulls, component_scales = list(tau = root)) else
      bt_regression(bt_design(~ 1, d), spread, list(y = d$y), laws, nulls, scale = scale)
  }
  independent <- prior_factor("normal", list(.3, .5), contrast = "independent")
  orthonormal <- prior_factor("mnormal", list(0, .5), contrast = "orthonormal")
  for (component in c(TRUE, FALSE)) {
    expect_error(scaled(difference, "meandif", component), "multivariate prior", class = bad)
    expect_error(scaled(joint, "treatment", component), "univariate prior", class = bad)
    # the same family with another contrast, as the alternative and as the null
    expect_error(scaled(joint, "orthonormal", component), class = "bt_error")
    expect_error(scaled(independent, "treatment", component), class = "bt_error")
    expect_error(scaled(orthonormal, "orthonormal", component, null = joint), class = "bt_error")
    expect_error(scaled(difference, "treatment", component, null = independent), class = "bt_error")
    expect_s3_class(scaled(orthonormal, "orthonormal", component, null = prior("point", list(0))), "bt_model")
    expect_s3_class(scaled(joint, "meandif", component), "bt_model")
    expect_s3_class(scaled(difference, "treatment", component), "bt_model")
  }
})

test_that("a mixture with a point at zero is a gate of its other components", {
  zero <- prior("point", list(0), prior_weights = 3)
  normal <- prior("normal", list(0, 1))
  wide <- prior("normal", list(0, 5), prior_weights = 2)
  gate <- bt_spike_gate(bt_mixture(list(zero, normal)))
  expect_s3_class(gate, "bt_gate")
  expect_equal(gate$probability, .25)
  expect_identical(gate$law, normal)
  three <- bt_spike_gate(bt_mixture(list(zero, normal, wide)))
  expect_equal(three$probability, .5)
  expect_equal(three$law$probability, c(1, 2) / 3)
  for (law in list(normal, bt_gate(normal), bt_mixture(list(normal, wide)))) expect_identical(bt_spike_gate(law), law)
})

test_that("the increments of several ordered factors are products of their shares", {
  data <- expand.grid(a = factor(1:3), b = factor(1:4), g = factor(c("u", "v")))
  d <- bt_design(~ a * b * g, data, contrast = c(a = "cumulative", b = "cumulative", g = "treatment"))
  half <- prior("normal", list(0, .5))
  law <- function(...) prior_ordered(half, ...)
  expect_error(prior_ordered(half, list(c(.5, .5))), "named by the ordered factors", class = "BayesTools_structured_law_error")
  expect_error(prior_ordered(half, id = c("p", "q")), "named by the ordered factors", class = "BayesTools_structured_law_error")
  draw <- function(term, law, n = 10L) bt_structured_rng(d, stats::setNames(list(law), term), n)
  expect_error(draw("a:b", law(c(.5, .5))), "Name the allocations", class = "BayesTools_structured_law_error")
  expect_error(draw("a:b", law(list(a = c(.2, .3, .5)))), "length does not match", class = "BayesTools_structured_law_error")
  expect_error(draw("a:b", law(list(g = 1))), "not ordered", class = "BayesTools_structured_law_error")
  expect_match(bt_law_info(law(list(a = c(.5, .5), b = list(alpha = c(2, 1, 1)))))$label, "a fixed shares 0.5, 0.5 b Dirichlet(2, 1, 1)", fixed = TRUE)

  # Every level of g has a total and shares of its own.
  set.seed(1)
  x <- as.matrix(draw("a:b:g", law(list(b = list(alpha = c(3, 1, 1)))), 2e4L))
  ids <- d$ids[d$terms == "a:b:g"]
  at <- d$columns[ids, ]
  expect_equal(unname(rowSums(x[, ids])), unname(x[, "ordered_total[1]"]))
  expect_equal(unname(x[, ids]), unname(x[, "ordered_total[1]"] * x[, paste0("ordered_share_1[", at[, "a"], "]")] * x[, paste0("ordered_share_2[", at[, "b"], "]")]))
  expect_lt(max(abs(colMeans(x[, paste0("ordered_share_2[", 1:3, "]")]) - c(3, 1, 1) / 5)), .01)

  expect_error(bt_structured_rng(d, list("a:b" = law(id = c(typo = "s"))), 10L), "not ordered in this term", class = "bt_error")

  # One ID shares the allocation of a factor with its main effect.
  shared <- law(id = "s")
  x <- as.matrix(bt_structured_rng(d, list(a = shared, b = law(), "a:b" = law(id = c(a = "s"))), 10L))
  expect_length(grep("^ordered_share_[0-9]+\\[1\\]$", colnames(x)), 3L)
  first <- d$ids[d$terms == "a"][1L]
  same <- d$ids[d$terms == "a:b"][d$columns[d$ids[d$terms == "a:b"], "a"] == 1L]
  expect_equal(unname(x[, first] / x[, "ordered_total[1]"]), unname(rowSums(x[, same]) / x[, "ordered_total[3]"]))
})

test_that("contrasts of several ordered factors reduce to those that they depend on", {
  d <- bt_design(~ a:b, expand.grid(a = factor(1:3), b = factor(1:4)), contrast = "cumulative")
  model <- function(law) {
    bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],1) }", list(y = numeric(12)), list(intercept = prior("normal", list(0, 1)), "a:b" = law))
  }
  total <- prior("normal", list(0, .5))
  ids <- d$ids[-1L]
  a <- d$columns[ids, "a"]
  b <- d$columns[ids, "b"]
  weights <- function(w) stats::setNames(as.numeric(w), ids)
  random <- model(prior_ordered(total, list(a = list(alpha = c(2, 1)))))
  # The last level of both factors has the total, that of b alone a share of a.
  expect_equal(bt_linear_probability(random, weights(ids %in% ids), .3)$below, stats::pnorm(.3, 0, .5))
  expect_equal(bt_linear_density(random, weights(a == 1), .3)$below,
               stats::integrate(function(s) stats::pnorm(.3 / s, 0, .5) * stats::dbeta(s, 2, 1), 0, 1)$value, tolerance = 1e-6)
  expect_error(bt_linear_density(random, weights(a == 1 & b == 1), .3), "several ordered factors", class = "BayesTools_linear_target_unavailable")
  fixed <- model(prior_ordered(total, list(a = c(.2, .8), b = c(.1, .3, .6))))
  expect_equal(bt_linear_probability(fixed, weights(a == 1 & b <= 2), .03)$below, stats::pnorm(.03, 0, .5 * .2 * .4))

  bounded <- model(prior_ordered(prior("uniform", list(-1, 2)), list(a = c(.2, .8))))
  states <- .linear_states(bounded, weights((a == 1) - (a == 2) * (b == 1)), TRUE, NULL)
  # The shares of b are at the vertex with .2 - .8 or at one with .2.
  expect_equal(unlist(.structured_limits(bounded, states)[c("lower", "upper")]), c(lower = -1.2, upper = .6))
})

test_that("intervals that meet by rounding are connected", {
  limits <- rbind(c(.1, .3), c(.1 + .2, .6))
  for (scale in c(1, 10, -1)) {
    scaled <- t(apply(scale * limits, 1L, sort))
    expect_equal(.connected_support(scaled, scale * .29), sort(scale * c(.1, .6)))
  }
  expect_equal(.connected_support(rbind(c(.1, .3), c(.3001, .6)), .29), c(.1, .3))
  # The contrast of a compulsory and an optional coefficient, whose parts meet at zero
  d    <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, 0, -1, 1)), scale = FALSE)
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }", list(y = c(0, .1, .2, .1)),
    priors = list(intercept = prior("point", list(0)), x = prior("uniform", list(0, .3)), z = prior("uniform", list(.1, .2))),
    nulls = list(z = prior("point", list(0))))
  for (scale in c(1, 10)) expect_equal(bt_continuous_support(spec, stats::setNames(scale * c(1, -3), d$ids[-1L]), at = 0), scale * c(-.6, .3))
  expect_equal(.connected_support(rbind(c(-Inf, 0), c(0, Inf), c(1, 2)), 1), c(-Inf, Inf))
})

test_that("an interaction of an ordered and a centered factor has only a point at zero", {
  data <- expand.grid(o = factor(c("a", "b", "c"), ordered = TRUE), f = factor(c("u", "v", "w")), x = 1:2)
  design <- bt_design(~ o * f, data, contrast = c(o = "cumulative", f = "meandif"))
  joint <- prior_factor("mnormal", list(0, 1), contrast = "meandif")
  ordered <- prior_ordered(prior("normal", list(0, 1)))
  expand <- function(law) bt_expand_priors(design, list(o = ordered, f = joint, "o:f" = law))
  for (law in list(joint, ordered, prior("normal", list(0, 1)), prior_jeffreys("location"))) expect_error(expand(law), "point at zero", class = "BayesTools_contrast_prior")
  expect_length(expand(prior("point", list(0))), 8L)
  expect_error(.r2_basis(design, "o:f", NULL, "exact"), "point at zero", class = "BayesTools_contrast_prior")
})
