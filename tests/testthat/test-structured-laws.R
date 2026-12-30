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

test_that("interactions refuse priors that depend on the order of the levels of a centered factor", {
  d <- expand.grid(f = factor(letters[1:3]), h = factor(c("u", "v")), x = 1:3)
  expand <- function(law, contrast) {
    bt_expand_priors(bt_design(~ f * h, d, contrast = contrast), list("f:h" = law))[["mu_f__xXx__h[1]"]]
  }
  law <- function(distribution, parameters = list(0, .5), ...) prior_factor(distribution, parameters, ..., contrast = "treatment")
  bad <- "BayesTools_basis_dependent_prior"
  three <- c(f = "meandif", h = "treatment")
  two <- c(f = "treatment", h = "orthonormal")
  positive <- law("normal", truncation = list(0, Inf))
  for (contrast in list(three, two)) {
    expect_error(expand(positive, contrast), "order of the levels", class = bad)
    expect_error(expand(law("normal", list(.2, .5)), contrast), class = bad)
    expect_identical(expand(law("normal"), contrast), law("normal"))
    expect_identical(expand(prior("point", list(0)), contrast), prior("point", list(0)))
  }
  # A contrast of two levels is unique up to its sign.
  expect_error(expand(law("cauchy"), three), class = bad)
  expect_identical(expand(law("cauchy"), two), law("cauchy"))
  expect_error(expand(law("normal", truncation = list(-1, 1)), three), class = bad)
  expect_identical(expand(law("normal", truncation = list(-1, 1)), two), law("normal", truncation = list(-1, 1)))
  joint <- prior_factor("mcauchy", list(0, .5), contrast = "meandif")
  expect_identical(expand(joint, three), joint)
  expect_identical(expand(positive, "treatment"), positive)
  expect_error(expand(prior("cauchy", list(0, .5)), three), class = bad)
  expect_error(expand(bt_mixture(list(prior("normal", list(0, 1)), prior("cauchy", list(0, 1)))), three), class = bad)
  # Each coordinate of a mixture has its own component.
  mixture <- function(...) bt_mixture(list(...))
  normals <- mixture(prior("normal", list(0, .1)), prior("normal", list(0, 1)))
  expect_error(expand(normals, three), class = bad)
  expect_identical(expand(normals, two), normals)
  # Mirror images with equal weights are symmetric.
  points <- function(weight) mixture(prior("point", list(-.2)), prior("point", list(.2), prior_weights = weight))
  shifted <- mixture(prior("normal", list(-.3, .1), list(-Inf, 0)), prior("normal", list(.3, .1), list(0, Inf)))
  expect_identical(expand(points(1), two), points(1))
  expect_identical(expand(shifted, two), shifted)
  expect_error(expand(points(2), two), class = bad)
  expect_error(expand(mixture(prior("normal", list(-.3, .1)), prior("normal", list(.3, .2))), two), class = bad)
  # A scalar prior of a main effect has the coordinates of the formula.
  main <- function(law, term) bt_expand_priors(bt_design(~ f + h, d, contrast = "meandif"), stats::setNames(list(law), term))
  expect_error(main(prior("cauchy", list(0, .5)), "f"), class = bad)
  expect_named(main(prior("cauchy", list(0, .5)), "mu_f[1]"), "mu_f[1]")
  expect_named(main(prior("normal", list(0, .5)), "f"), c("mu_f[1]", "mu_f[2]"))
  expect_named(main(prior("normal", list(0, .5), list(0, Inf)), "h"), "mu_h")
  expect_error(main(normals, "f"), class = bad)
  # a flat prior is the same for every order
  expect_named(main(prior_jeffreys("location"), "f"), c("mu_f[1]", "mu_f[2]"))
  # equal truncated uniform laws
  uniform <- function(...) prior("uniform", ...)
  halves <- bt_mixture(list(uniform(list(-1, 1), list(-1, 0)), uniform(list(-1, 1), list(0, 1))))
  for (law in list(uniform(list(-1, 1)), uniform(list(-1, 2), list(-1, 1)), halves)) expect_true(.symmetric_law(law))
  expect_false(.symmetric_law(uniform(list(-1, 1), list(-1, .5))))
  expect_named(bt_expand_priors(bt_design(~ f + h, d, contrast = three), list(h = positive)), "mu_h")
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

test_that("intervals that meet by rounding are connected", {
  for (limits in list(rbind(c(.1, .3), c(.1 + .2, .6)), rbind(c(-.3, 0), c(3 * .1 - .3, .6)), rbind(c(-.6, .3 - 3 * .1), c(0, .3)))) {
    for (scale in c(1, 10, -1)) {
      scaled <- t(apply(scale * limits, 1L, sort))
      expect_equal(.connected_support(scaled, scale * .29), sort(scale * range(limits)))
    }
  }
  expect_equal(.connected_support(rbind(c(.1, .3), c(.3001, .6)), .29), c(.1, .3))
  # The contrast of a compulsory and an optional coefficient
  d    <- bt_design(~ x + z, data.frame(x = c(-1, 0, 1, 2), z = c(1, 0, -1, 1)), scale = FALSE)
  spec <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }", list(y = c(0, .1, .2, .1)),
    priors = list(intercept = prior("point", list(0)), x = prior("uniform", list(0, .3)), z = prior("uniform", list(.1, .2))),
    nulls = list(z = prior("point", list(0))))
  for (scale in c(1, 10)) expect_equal(bt_continuous_support(spec, stats::setNames(scale * c(1, -3), d$ids[-1L]), at = 0), scale * c(-.6, .3))
  expect_equal(.connected_support(rbind(c(-Inf, 0), c(0, Inf), c(1, 2)), 1), c(-Inf, Inf))
})
