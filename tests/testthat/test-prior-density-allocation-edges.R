skip_if_not_test_profile("unit")

test_that("the stored grid of an allocation product holds its exact ordinates", {

  # The continuous part of an allocated SD or variance is stored on its
  # display grid with y * mass the route density at each stored x, which is
  # the public ordinate wherever that is exact (an infinite ordinate leaves
  # the grid; a refused one stores the plotted display estimate). Before, the
  # grid was rescaled by its rectangle sum on the linear grid, so where the
  # density is infinite at zero the stored heights were 0.86 (two-share SD,
  # Dirichlet(0.5, 0.5) twice) and 0.69, 0.38 and 0.12 (one-share variances,
  # Beta(5, 5), Beta(1, 1), Beta(0.5, 0.5)) of the exact ones.
  gamma <- prior("gamma", list(2, 2))
  multipliers <- list(
    one_55 = .prior_allocation_share(5, 5, 2, 1),
    one_11 = .prior_allocation_share(1, 1, 2, 1),
    one_hh = .prior_allocation_share(.5, .5, 2, 1),
    two_hh = .prior_allocation_share_product(c(.5, .5), c(.5, .5), 4, 1),
    two_15 = .prior_allocation_share_product(c(1.5, 4), c(2.5, 2), 2, 1)
  )
  for(name in names(multipliers)) for(square in c(FALSE, TRUE)) for(gate in c(0, .3)){
    info <- paste(name, square, gate)
    multiplier <- multipliers[[name]]
    multiplier$weight <- 1 - gate
    components <- c(if(gate > 0) list(.prior_allocation_point(0, gate)), list(multiplier))
    density <- .prior_allocation_product_density(gamma, components, square = square)
    expect_equal(density$density$mass, 1 - gate, tolerance = 1e-15, info = info)
    expect_null(attr(density, "grid_normalization"), info = info)
    x <- density$density$x
    height <- density$density$y * density$density$mass
    expect_true(all(is.finite(height)), info = info)
    # every value of one-share grids, a spread of values (the first ones
    # among them) of two-share grids, whose ordinates take 0.15 s each
    checked <- if(startsWith(name, "one")) seq_along(x) else
      sort(unique(c(1:3, round(seq(1, length(x), length.out = 8)))))
    exact <- 0L
    for(i in checked){
      ordinate <- prior_density_ordinate(density, x[i])
      if(isTRUE(ordinate$exact) && is.finite(ordinate$log_density)){
        exact <- exact + 1L
        expect_lt(abs(height[i] / exp(ordinate$log_density) - 1), 1e-10, label = paste(info, x[i]))
      }else if(isTRUE(ordinate$exact)){
        expect_identical(height[i], exp(ordinate$log_density), label = paste(info, x[i]))
      }else{
        route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
        expect_identical(height[i], .prior_density_route_density(route, x[i]), label = paste(info, x[i]))
      }
    }
    expect_gt(exact, length(checked) - 2L, label = info)
  }
})

test_that("the stored grid of an allocated variance keeps the knots of its lattice", {

  # The variance of a Gamma(2, 2) scale with a Beta(2, 3) share: the route
  # density at the lower end 0 is not finite, so the first knot moves inward
  # by 1e-3 of the spacing. The stored values are the knots of the equally
  # spaced lattice (within 1e-3 of its spacing) with their heights: the route
  # density is evaluated on the 256 knots, at the moved first knot and at the
  # last stored value, and not a second time on the respaced grid (it
  # evaluated 254 values again, which took about twice the time).
  original <- .prior_density_route_density
  batches <- integer()
  local_mocked_bindings(.prior_density_route_density = function(route, x, batch_singular = FALSE){
    if(.prior_density_route_side_limits(route)) batches <<- c(batches, length(x))
    original(route, x, batch_singular)
  })
  multipliers <- list(.prior_allocation_share(2, 3, 1, 1))
  density <- .prior_allocation_product_density(prior("gamma", list(2, 2)), multipliers, square = TRUE)
  expect_identical(batches, c(256L, 1L, 1L))
  limits <- .prior_allocation_product_range(list(source_prior = prior("gamma", list(2, 2)), multipliers = multipliers),
                                            .prior_linear_density_tail_prob())^2
  lattice <- seq(limits[1L], limits[2L], length.out = 256L)
  x <- density$density$x
  expect_lt(max(abs(x - lattice[seq_along(x)])) / diff(lattice[1:2]), 1e-3 * (1 + 1e-6))
})

test_that("a value at an end or a corner of the support takes the one-sided limit from inside", {

  # X = T sqrt(S), T ~ U(1, 2), S ~ Beta(a, b): the image of the bound 1 of T
  # at the end 1 of S is the SD 1, inside the support, where the density is
  # continuous; the image of the bound 2 is the end 2 of the support, where
  # its limit is 0. f(x) = int_{x^2 / 4}^{min(1, x^2)} f_S(s) / sqrt(s) ds
  # = B(a - 1/2, b) / B(a, b) (I_{min(1, x^2)}(a - 1/2, b) - I_{x^2 / 4}(a - 1/2, b)),
  # and the variance X^2 has the density f(sqrt(v)) / (2 sqrt(v)) (at 1 and 4).
  # Since #160 these ordinates were refused. A value within 1e-10 relative of
  # a computed end is read as that end: 1e-12 beside it on either side gives
  # the same ordinate (a variance 1e-12 beside the corner 1 the SD corner's
  # limit times its own Jacobian 1 / (2 sqrt(v))), checked for S ~ U(0, 1).
  reference <- function(x, a, b){
    if(x >= 2) return(0)
    beta(a - .5, b) / beta(a, b) * (stats::pbeta(min(1, x^2), a - .5, b) - stats::pbeta(x^2 / 4, a - .5, b))
  }
  for(shape in list(c(1, 1), c(2, 3), c(1, .5), c(3, 1.5))) for(square in c(FALSE, TRUE)){
    density <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                                 list(.prior_allocation_share(shape[1], shape[2], 1, 1)), square = square)
    for(sd in c(1, 2)){
      x <- if(square) sd^2 else sd
      label <- paste(c(shape, square, x), collapse = " ")
      expected <- reference(sd, shape[1], shape[2]) / (if(square) 2 * sd else 1)
      ordinate <- prior_density_ordinate(density, x)
      expect_true(ordinate$exact, label = label)
      if(expected == 0){
        expect_identical(ordinate$behavior, "zero", label = label)
        expect_identical(ordinate$log_density, -Inf, label = label)
      }else{
        expect_lt(abs(exp(ordinate$log_density) / expected - 1), 1e-10, label = label)
      }
      for(beside in if(identical(shape, c(1, 1))) x * (1 + c(-1, 1) * 1e-12)){
        other <- prior_density_ordinate(density, beside)
        expect_identical(other[c("exact", "behavior")], ordinate[c("exact", "behavior")], label = paste(label, beside))
        if(expected == 0){
          expect_identical(other$log_density, -Inf, label = paste(label, beside))
        }else{
          expect_lt(abs(other$log_density - ordinate$log_density), 1e-11, label = paste(label, beside))
        }
      }
    }
  }

  # the variance 3 T^2 S, S ~ U(0, 1): the corners 3 and 12, which the code
  # computes one unit in the last place beside them; f(v) = 1/6 on (0, 3]
  # (int_1^2 1 / (3 t^2) dt) and (sqrt(3 / v) - 1/2) / 3 on [3, 12]
  variance <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                                list(.prior_allocation_share(1, 1, 3, 1)), square = TRUE)
  for(v in c(3, 6)){
    ordinate <- prior_density_ordinate(variance, v)
    expect_true(ordinate$exact, label = v)
    expect_lt(abs(exp(ordinate$log_density) / ((sqrt(3 / v) - .5) / 3) - 1), 1e-10, label = v)
  }
  ordinate <- prior_density_ordinate(variance, 12)
  expect_true(ordinate$exact)
  expect_identical(ordinate$behavior, "zero")

  # the product of two shares S_1 S_2 (the law of log(S_1 S_2)) with k = 4:
  # the SD 2 (variance 4) is the image of the bound 1 at the end of the law
  # and the SD 4 (variance 16) the end of the support. f(x) =
  # int f_P(p) / sqrt(k p) dp over p in [x^2 / (4 k), min(1, x^2 / k)], by
  # integrate() over S_1 (with 1 - S_1 = t^(1 / b_1), which removes its
  # power at 1) of the closed form over S_2
  two_reference <- function(x, alpha, beta, k){
    lo <- x^2 / (4 * k)
    hi <- min(1, x^2 / k)
    if(lo >= hi) return(0)
    a <- alpha[2] - .5
    inner <- function(s) beta(a, beta[2]) / beta(alpha[2], beta[2]) *
      (stats::pbeta(pmin(1, hi / s), a, beta[2]) - stats::pbeta(pmin(1, lo / s), a, beta[2]))
    outer <- function(t){
      s <- 1 - t^(1 / beta[1])
      s^(alpha[1] - 1) / (beta(alpha[1], beta[1]) * beta[1]) / sqrt(s) * inner(s)
    }
    breaks <- sort(unique(c(0, if(hi < 1) (1 - hi)^beta[1], (1 - lo)^beta[1])))
    total <- 0
    for(i in seq_len(length(breaks) - 1L)){
      total <- total + stats::integrate(outer, breaks[i], breaks[i + 1L], rel.tol = 1e-13, subdivisions = 1000L)$value
    }
    total / sqrt(k)
  }
  for(case in list(list(alpha = c(2, 1.5), beta = c(1, 3)), list(alpha = c(1, 1), beta = c(.4, .3)))){
    for(square in c(FALSE, TRUE)){
      density <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                                   list(.prior_allocation_share_product(case$alpha, case$beta, 4, 1)),
                                                   square = square)
      for(sd in c(2, 4)){
        x <- if(square) sd^2 else sd
        label <- paste(c(case$alpha, case$beta, square, x), collapse = " ")
        expected <- two_reference(sd, case$alpha, case$beta, 4) / (if(square) 2 * sd else 1)
        ordinate <- prior_density_ordinate(density, x)
        expect_true(ordinate$exact, label = label)
        if(expected == 0){
          expect_identical(ordinate$log_density, -Inf, label = label)
        }else{
          expect_lt(abs(exp(ordinate$log_density) / expected - 1), 1e-10, label = label)
        }
      }
    }
  }

  # a gate scales the limit; a point hypothesis at the corner uses it
  gated <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                             list(.prior_allocation_point(0, .3), .prior_allocation_share(2, 3, 1, .7)))
  ordinate <- prior_density_ordinate(gated, 1)
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / (.7 * reference(1, 2, 3)) - 1), 1e-10)
  density <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(.prior_allocation_share(2, 3, 1, 1)))
  draws <- structure(seq(.5, 1.8, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, 2))
  point <- hypothesis_BF(draws, hypothesis = "x = 1", parameter = "x", include_densities = TRUE)
  expect_lt(abs(point$prior_density / reference(1, 2, 3) - 1), 1e-10)

  # the tolerance holds at a primitive bound as well: U(1, 2) just above 2 is
  # read as 2 (the density 1 from inside), farther above it is 0
  uniform <- prior("uniform", list(1, 2))
  expect_identical(prior_density_ordinate(uniform, 2 * (1 + 1e-12))$log_density, 0)
  expect_identical(prior_density_ordinate(uniform, 2 * (1 + 1e-9))$log_density, -Inf)

  # through a change of units the tolerance is tested in the units of the
  # requested value: U(1, 1 + 1e-6) centred and scaled to [0, 1], and
  # Y = X - 10 with X ~ U(10, 20), have the density 0 at -5e-5 and -5e-10,
  # whose inverses lie within the tolerance of the source ends 1 and 10 (they
  # were read as those ends, and Savage_Dickey_BF() was Inf); the bound
  # itself, and a value within 1e-12 of the nonzero bound 10, take the limit
  mapped <- function(source, ...){
    density <- .prior_linear_combination_density(list(x = source), c(x = 1))
    for(map in list(...)){
      density <- .prior_density_output_transform(density, .bt_posterior_transformation("lin", map))
    }
    density
  }
  scaled <- mapped(prior("uniform", list(1, 1 + 1e-6)), list(a = -1, b = 1), list(a = 0, b = 1e6))
  shifted <- mapped(prior("uniform", list(10, 20)), list(a = -10, b = 1))
  for(case in list(list(scaled, -5e-5), list(shifted, -5e-10))){
    expect_identical(prior_density_ordinate(case[[1L]], case[[2L]])$log_density, -Inf, label = case[[2L]])
    expect_false(prior_ordinate_status(case[[1L]], case[[2L]])$eligible, label = case[[2L]])
  }
  expect_lt(abs(exp(prior_density_ordinate(scaled, 0)$log_density) - 1), 1e-9)
  for(value in c(0, 10 - 1e-12, 10 + 1e-12)){
    expect_lt(abs(exp(prior_density_ordinate(shifted, value)$log_density) / .1 - 1), 1e-12, label = value)
  }

  # the band includes the rounding of the image's computation: 3 X - 0.3,
  # X ~ U(0.1, 1), maps the bound 0.1 to 3 * 0.1 - 0.3 = 5.6e-17, and 0 is
  # that bound, with the limit 1 / 2.7 (it was 0, and the point hypothesis
  # refused), through posterior_transform() and the scalar affine route
  # (0 - Y for a point Y at 0.3); the Bayes factors are in the next test
  lowered <- mapped(prior("uniform", list(.1, 1)), list(a = -.3, b = 3))
  affine <- .prior_linear_combination_density(list(x = prior("uniform", list(.1, 1)), y = prior("point", list(.3))),
                                              c(x = 3, y = -1))
  for(density in list(lowered, affine)){
    expect_lt(abs(exp(prior_density_ordinate(density, 0)$log_density) * 2.7 - 1), 1e-12)
    expect_true(prior_ordinate_status(density, 0)$eligible)
  }

  # a value at the image of the end of a piece next to a gap takes that end's
  # limit: U(0, 1) and U(2, 3) shifted by -2 at 0 (0.5), and an allocated SD
  # with pieces [0.25, 0.5] and [1, 2] shifted by -0.5 at 0 and at -2e-11,
  # whose inverse is within the band of the end 0.5 in the source's units (2)
  gap <- mapped(prior_mixture(list(prior("uniform", list(0, 1)), prior("uniform", list(2, 3)))), list(a = -2, b = 1))
  allocation <- .prior_density_output_transform(
    .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                      list(.prior_allocation_point(.25, .5), .prior_allocation_point(1, .5))),
    .bt_posterior_transformation("lin", list(a = -.5, b = 1))
  )
  for(case in list(list(gap, 0, .5), list(allocation, c(0, -2e-11), 2))){
    for(value in case[[2L]]){
      expect_lt(abs(exp(prior_density_ordinate(case[[1L]], value)$log_density) / case[[3L]] - 1), 1e-12, label = value)
    }
  }

  # sqrt(9 X), X ~ Exp(1) on [1, Inf), at its lower end 3: 2 / 3
  root <- .bt_parameter_prior_density_transformed(prior("exp", list(1), truncation = list(lower = 1, upper = Inf)),
                                                  list(type = "sqrt_scale", scale = 9), 64L, 1e-4)
  ordinate <- prior_density_ordinate(root, 3)
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / (2 / 3) - 1), 1e-10)
})

test_that("a point hypothesis that the prior reads at an end is read at that end by the posterior", {

  # Draws of X ~ U(0.1, 1) through posterior_transform() under 3 X - 0.3 and
  # 0.3 - 3 X: their exact support ends at 5.6e-17 and -5.6e-17, the images
  # of 0.1, where the prior ordinate reads the null 0 (1 / 2.7). Its Bayes
  # factor is the one of the null 0.1 for X, through both functions (the
  # posterior density was 0 below the bound and the Bayes factor Inf); so is
  # the one of 0.1 (1 - 1e-11) for X, within the relative band of 0.1. A null
  # beyond the band keeps the classed refusal of its zero prior ordinate.
  values <- cbind(theta = seq(.1, 1, length.out = 501))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)), list(theta = prior("uniform", list(.1, 1))))
  source <- parameter_mixed_posterior(fit, parameter_catalog_resolve(parameter_catalog(fit), "theta"))
  bayes_factors <- function(posterior, null, ...){
    c(Savage_Dickey_BF(posterior, null, silent = TRUE, ...),
      hypothesis_BF(posterior, hypothesis = sprintf("theta = %.17g", null), parameter = "theta", ...)$BF)
  }
  reference <- bayes_factors(source, .1)
  expect_true(all(is.finite(reference)))
  expect_lt(max(abs(bayes_factors(source, .1 * (1 - 1e-11)) / reference - 1)), 1e-10)
  for(map in list(list(a = -.3, b = 3), list(a = .3, b = -3))){
    transformed <- posterior_transform(source, "lin", map)
    expect_lt(max(abs(bayes_factors(transformed, 0) / reference - 1)), 1e-10, label = map$b)
    beyond <- -sign(map$b) * 1e-12
    expect_error(Savage_Dickey_BF(transformed, beyond, silent = TRUE), class = "BayesTools_zero_ordinate")
    expect_error(hypothesis_BF(transformed, hypothesis = sprintf("theta = %.17g", beyond), parameter = "theta"),
                 class = "BayesTools_zero_ordinate")
  }

  # The same holds for a pooled posterior: a spike at 0 and the slab U(0.1,
  # 1) with equal weights, and a spike with two slabs of that support (the
  # pooled support dropped the band of the bound, and both gave Inf); for
  # the components of a mixture with different supports: fitted models with
  # U(0.1, 1) and U(0, 2), and an equal mixture of U(0.1, 1) and U(0.4, 1.3)
  # at the image 0 of 0.4 under 3 X - 1.2 (with the null of each component
  # left as it is, the component with the bound reads it outside its
  # support: 5.95 for 2.35, 2.0 for 1.0); and for a stored posterior density
  # (density_method = "precomputed").
  z <- seq(.001, .999, length.out = 501)
  mixture <- function(prior, values, indicator){
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(cbind(theta = values, theta_indicator = indicator))),
                                       list(theta = prior))
    parameter_mixed_posterior(fit, parameter_catalog_resolve(parameter_catalog(fit), "theta"))
  }
  slab <- prior("uniform", list(.1, 1))
  spike <- mixture(prior_spike_and_slab(slab, prior("point", list(.5))), c(rep(0, 501), .1 + .9 * z), rep(0:1, each = 501))
  slabs <- mixture(prior_mixture(list(prior("point", list(0)), slab, prior("normal", list(.5, 1), list(.1, 1)))),
                   c(rep(0, 501), .1 + .9 * z, .1 + .9 * z^2), rep(1:3, each = 501))
  overlap <- mixture(prior_mixture(list(slab, prior("uniform", list(.4, 1.3)))), c(.1 + .9 * z, .4 + .9 * z),
                     rep(1:2, each = 501))
  models <- lapply(list(list(slab, .1 + .9 * z), list(prior("uniform", list(0, 2)), 2 * z)), function(model){
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(cbind(theta = model[[2L]]))), list(theta = model[[1L]]))
    list(fit = fit, marglik = bridgesampling_object(0), prior_weights = 1)
  })
  averaged <- suppressWarnings(marginal_posterior(
    mix_posteriors(models, parameters = "theta", is_null_list = list(theta = c(FALSE, FALSE)), seed = 1, n_samples = 2000),
    "theta", use_formula = FALSE, prior_samples = TRUE, n_samples = 128
  ))
  stored <- source
  grid <- seq(.1, 1, length.out = 101)
  posterior_metadata(stored, "posterior_density") <- posterior_density_attribute(
    grid, (1 + 2 * (grid - .1) / .9) / 1.8, method = "grid", density_method = "precomputed",
    support = posterior_support_attribute(c(.1, 1)))
  for(case in list(list("spike", spike, .1, -.3), list("slabs", slabs, .1, -.3), list("models", averaged, .1, -.3),
                   list("overlap", overlap, .4, -1.2), list("stored", stored, .1, -.3, density_method = "precomputed"))){
    method <- case[-(1:4)]
    reference <- do.call(bayes_factors, c(list(case[[2L]], case[[3L]]), method))
    expect_true(all(is.finite(reference)), label = case[[1L]])
    transformed <- posterior_transform(case[[2L]], "lin", list(a = case[[4L]], b = 3))
    expect_lt(max(abs(do.call(bayes_factors, c(list(transformed, 0), method)) / reference - 1)), 1e-10, label = case[[1L]])
  }
})

test_that("a corner whose limit is not established is refused", {

  # a scale prior Beta(2, 0.5) and a share Beta(1, 0.5), both infinite at the
  # corner 1
  singular <- .prior_allocation_product_density(prior("beta", list(2, .5)), list(.prior_allocation_share(1, .5, 1, 1)))
  ordinate <- prior_density_ordinate(singular, 1)
  expect_false(ordinate$exact)
  expect_identical(ordinate$behavior, "unknown")
  expect_match(ordinate$reason, "are both infinite or not classified", fixed = TRUE)
})

test_that("the law of an allocation takes the limits of the components that reach each side", {

  # Gate states of an allocated SD: 0.5 on T ~ U(1, 2) and 0.5 on T sqrt(S),
  # S ~ U(0, 1), whose density is x on [0, 1]. At 1 the density jumps from
  # 0.5 on its left (T sqrt(S)) to 1 on its right (both): the ordinate, and a
  # point hypothesis, is refused with a classed condition naming both limits
  # (the branch served the right limit, also with an atom at 0 in a
  # redistributed SD); the batched density, which stored grids and plots
  # draw, takes the larger limit.
  jump <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                            list(.prior_allocation_point(1, .5), .prior_allocation_share(1, 1, 1, .5)))
  ordinate <- prior_density_ordinate(jump, 1)
  expect_false(ordinate$exact)
  expect_match(ordinate$reason, "from the limit 0.5 on its left to 1 on its right", fixed = TRUE)
  expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  expect_false(prior_ordinate_status(jump, 1)$eligible)
  expect_lt(abs(exp(prior_density_ordinate(jump, .99)$log_density) / (.5 * .99) - 1), 1e-10)
  route <- .prior_density_route_from_adaptive(attr(jump, "adaptive_evaluation", exact = TRUE))
  expect_equal(.prior_density_route_density(route, 1), 1, tolerance = 1e-10)
  draws <- structure(seq(.2, 1.9, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- jump
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, 2))
  expect_error(hypothesis_BF(draws, hypothesis = "x = 1", parameter = "x"), class = "BayesTools_inexact_ordinate")

  # through a transformation the refusal names the limits divided by the
  # Jacobian, on swapped sides for a decreasing map, and keeps its condition:
  # the square jumps at 1 from 0.25 to 0.5, -2 times the SD at -2 from 0.5 to
  # 0.25, exp at e from 0.5 / e to 1 / e, tanh at tanh(1) from 0.5 cosh(1)^2
  # to cosh(1)^2, and the inverse square at 1 from 0.5 to 0.25 (all named the
  # SD's limits, and the condition was lost)
  for(case in list(list("exp_lin", list(a = 0, b = 2), 1, "from the limit 0.25 on its left to 0.5 on its right"),
                   list("lin", list(a = 0, b = -2), -2, "from the limit 0.5 on its left to 0.25 on its right"),
                   list("exp", NULL, exp(1), "from the limit 0.1839397 on its left to 0.3678794 on its right"),
                   list("tanh", NULL, tanh(1), "from the limit 1.190549 on its left to 2.381098 on its right"),
                   list("exp_lin", list(a = 0, b = -2), 1, "from the limit 0.5 on its left to 0.25 on its right"))){
    transformed <- .prior_density_output_transform(jump, .bt_posterior_transformation(case[[1L]], case[[2L]]))
    ordinate <- prior_density_ordinate(transformed, case[[3L]])
    expect_false(ordinate$exact, label = case[[4L]])
    expect_match(ordinate$reason, case[[4L]], fixed = TRUE, label = case[[4L]])
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }

  # the batched density reads a value at the image of a component's end at
  # that end: the variance of a gated scale drawn from U(1, 3) or U(2, 4)
  # jumps at 9 from 1/24 to 1/48, and is the larger limit there (the inverse
  # 3.0000000000000004 of 9 dropped the component ending at 3, and stored
  # grids and plots held 1/48)
  scales <- prior_mixture(list(prior("uniform", list(1, 3)), prior("uniform", list(2, 4))))
  variance <- .prior_allocation_product_density(scales, list(.prior_allocation_point(0, .5), .prior_allocation_point(1, .5)),
                                                square = TRUE)
  route <- .prior_density_route_from_adaptive(attr(variance, "adaptive_evaluation", exact = TRUE))
  expect_lt(abs(.prior_density_route_density(route, 9) * 24 - 1), 1e-12)

  # point multipliers 1/4 and 1 of T with weights 1/2: the support [0.25, 0.5]
  # and [1, 2] has a gap, whose ends take their one-sided limits 2 and 0.5
  # (review 2, P2.2); point multipliers 1/2 and 1 with weights 1/3 and 2/3
  # meet at 1 with the common limit 2/3 on both sides (review 2, P2.5: the
  # weighted sum of both components there is 4/3), also in the stored grid
  gap <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                           list(.prior_allocation_point(.25, .5), .prior_allocation_point(1, .5)))
  expect_identical(prior_density_ordinate(gap, .5)$log_density, log(2))
  expect_identical(prior_density_ordinate(gap, 1)$log_density, log(.5))
  junction <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                                list(.prior_allocation_point(.5, 1 / 3), .prior_allocation_point(1, 2 / 3)),
                                                n_grid = 25L, tail_prob = 2^-12)
  ordinate <- prior_density_ordinate(junction, 1)
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / (2 / 3) - 1), 1e-12)
  stored <- junction$density$y * junction$density$mass
  expect_true(any(junction$density$x == 1))
  expect_lt(abs(stored[junction$density$x == 1] / (2 / 3) - 1), 1e-12)

  # a mixture of declared priors keeps the weighted sum of its components'
  # ordinates, each the limit inside its own closed support at its bounds:
  # U(0, 1) and U(0, 0.5) at 0.5 is 0.5 * 1 + 0.5 * 2
  nested <- prior_mixture(list(prior("uniform", list(0, 1)), prior("uniform", list(0, .5))))
  expect_equal(exp(prior_density_ordinate(nested, .5)$log_density), 1.5, tolerance = 1e-12)
})

test_that("a transformed law without an allocation evaluates the inverse of a value as it is", {

  # Only allocation laws read a value at the image of a source end as that
  # end in the batched route (the previous test). An equal mixture of
  # U(0, 1) and U(1, 2) is uniform on [0, 2]; under 0.1 + 0.3 X its plot is
  # 1 / 0.6 at 0.4 and on both sides, with area 1 (it drew 1 / 0.3 at 0.4,
  # the closed ends of both components summed, and the area of 41 points was
  # 1.025). The variance of a random-effect SD drawn equally from U(1, 3) and
  # U(3, 5) is 1/24 at 9 (it was 1/12).
  meeting <- prior_mixture(list(prior("uniform", list(0, 1)), prior("uniform", list(1, 2))))
  affine <- .prior_linear_combination_density(list(x = meeting), c(x = 1), output_transformation = "lin",
                                              output_transformation_arguments = list(a = .1, b = .3))
  curve <- .prior_linear_density_to_plot_data(affine, n_points = 41L, x_range = c(.1, .7))$density
  at <- which(abs(curve$x - .4) < 1e-12)
  expect_gt(length(at), 0L)
  expect_lt(max(abs(curve$y[c(min(at) - 1L, at, max(at) + 1L)] * .6 - 1)), 1e-12)
  expect_lt(abs(sum(diff(curve$x) * (curve$y[-1L] + curve$y[-length(curve$y)]) / 2) - 1), 1e-3)

  # a mixture of fitted models reads values at the images of source ends at
  # those ends only when every model's continuous law is an allocation; with
  # another model, every model evaluates the inverse as it is. With equal
  # weights under the same map, the mixture above beside a gated allocated SD
  # with slab U(3, 4) is 0.5 / 0.6 at the junction 0.4 and beside it (it read
  # both closed ends there, 1 / 0.6), with the area 0.5 on [0.1, 0.7]; beside
  # a slab U(1, 2) with multipliers 0, 0.5 and 1 (probabilities 1/4, 1/4,
  # 1/2) it is 0.5 / 0.3 on both sides of 0.4, with the area 0.4 on [0.28,
  # 0.52]; U(0, 1) and U(1, 2) with weights 3/4 and 1/4 beside a slab U(1, 2)
  # gated with probability 1/2 are 0.375 / 0.3 there, with the area 0.375 on
  # [0.25, 0.55] (the end 1 read for the allocated model was given to the
  # other model as well: 2.5 at 0.4, and areas 0.405 and 0.384). Two
  # allocated models squared read the image 9 of the end 3 of a slab U(2, 3)
  # at that end, 0.5 0.75 / 6 (its inverse is 3.0000000000000004).
  ensemble <- function(models, map = list("lin", list(a = .1, b = .3))){
    models <- lapply(models, .prior_linear_density_materialize)
    mixed <- .prior_linear_density_mix(models, c(.5, .5), dx = NA_real_, n_grid = 65L)
    attr(mixed, "adaptive_evaluation") <- list(kind = "density_mixture",
                                               arguments = list(dists = models, weights = c(.5, .5), n_grid = 65L))
    .prior_density_output_transform(mixed, .bt_posterior_transformation(map[[1L]], map[[2L]]))
  }
  declared <- function(prior) .prior_linear_combination_density(list(x = prior), c(x = 1))
  gated <- function(lower, ...) .prior_allocation_product_density(prior("uniform", list(lower, lower + 1)), list(...))
  point <- .prior_allocation_point
  weighted <- prior_mixture(list(prior("uniform", list(0, 1), prior_weights = 3), prior("uniform", list(1, 2))))
  cases <- list(
    list(ensemble(list(declared(meeting), gated(3, point(0, .25), point(1, .75)))), .5 / .6, c(.1, .7), .5),
    list(ensemble(list(declared(meeting), gated(1, point(0, .25), point(.5, .25), point(1, .5)))), .5 / .3,
         c(.28, .52), .4),
    list(ensemble(list(declared(weighted), gated(1, point(0, .5), point(1, .5)))), .375 / .3, c(.25, .55), .375)
  )
  for(case in cases){
    route <- .prior_density_route_from_adaptive(attr(case[[1L]], "adaptive_evaluation", exact = TRUE))
    expect_lt(max(abs(.prior_density_route_density(route, c(.39, .4, .41)) / case[[2L]] - 1)), 1e-12, label = case[[4L]])
    curve <- .prior_linear_density_to_plot_data(case[[1L]], n_points = 41L, x_range = case[[3L]])$density
    area <- sum(diff(curve$x) * (curve$y[-1L] + curve$y[-length(curve$y)]) / 2)
    expect_lt(abs(area / case[[4L]] - 1), 1e-10, label = case[[4L]])
  }
  allocated <- ensemble(list(gated(1, point(.25, .5), point(1, .5)), gated(2, point(0, .25), point(1, .75))),
                        list("exp_lin", list(a = 0, b = 2)))
  route <- .prior_density_route_from_adaptive(attr(allocated, "adaptive_evaluation", exact = TRUE))
  expect_lt(abs(.prior_density_route_density(route, 9) / .0625 - 1), 1e-12)

  data <- data.frame(id = factor(rep(1:4, each = 3)))
  formula <- JAGS_formula(~ 1 + (1 | id), "mu", data, list(intercept = prior("normal", list(0, 1))),
                          prior_random = prior_random(id = random_block(sd = prior_mixture(list(
                            prior("uniform", list(1, 3)), prior("uniform", list(3, 5)))))))
  fit <- .prior_monitor_test_fit(formula, unique(c("mu_intercept", JAGS_to_monitor(formula$prior_list),
                                                   formula$formula_design$random_effects[[1L]]$sd_parameter_names)))
  variance <- parameter_prior_density(
    fit, parameter_catalog_resolve(parameter_catalog(fit, transform_scaled = FALSE), "(mu) var(intercept)"),
    n_grid = 65L
  )
  route <- .prior_density_route_from_adaptive(attr(variance, "adaptive_evaluation", exact = TRUE))
  expect_lt(abs(.prior_density_route_density(route, 9) * 24 - 1), 1e-12)
})

test_that("a variance point hypothesis of a fit is classified at the written variance", {

  # A mean-variance allocation of three group SDs with T ~ U(1, 2) and the
  # Dirichlet(1, 0.5, 0.5) weights: the variance of group a is 3 T^2 S,
  # S ~ Beta(1, 1), whose density at 3 (the image of the bound 1 of T) is
  # 1/2 int_1^2 1 / (3 t^2) dt = 1/6 (closed form, continuous there).
  data <- data.frame(group = factor(rep(letters[1:3], 2)), study = factor(rep(c("s1", "s2"), each = 3)))
  formula <- JAGS_formula(~ 0 + group + random(0 + group | study, name = "study", covariance = "diag"),
                          parameter = "mu", data = data,
                          prior_list = list(group = prior_factor("normal", list(0, 1), contrast = "independent")),
                          prior_random = prior_random(
                            study = random_block(contrasts = c(group = "independent")),
                            allocation = random_variance_allocation(
                              name = "het", terms = "study", target = "sd_component", scale = "mean_variance",
                              sd = prior("uniform", list(1, 2)), weights = prior("dirichlet", list(c(1, .5, .5))))))
  term <- formula$formula_design$random_effects[[1L]]
  allocation <- term$sd_binding$allocations[[1L]]
  set.seed(1024)
  n <- 400L
  gamma_draws <- matrix(stats::rgamma(n * 3, c(rep(1, n), rep(.5, 2 * n))), n, 3)
  shares <- gamma_draws / rowSums(gamma_draws)
  scale <- stats::runif(n, 1, 2)
  values <- cbind(matrix(0, n, 3), scale, shares, scale * sqrt(3 * shares))
  colnames(values) <- c(paste0("mu_group[", 1:3, "]"), allocation$source_node,
                        paste0(allocation$weight_name, "[", 1:3, "]"), term$sd_parameter_names)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)), formula$prior_list,
                                     formula_design = list(mu = formula$formula_design))
  point <- hypothesis_BF(fit, "(mu) var(group[a]) = 3", include_densities = TRUE, seed = 5)
  expect_lt(abs(point$prior_density / (1 / 6) - 1), 1e-10)
})

test_that("an allocation display grid without any value is a classed error", {

  # The variance of T sqrt(S), T, S ~ Beta(1, 0.2), has no display value with
  # a finite density at n_grid = 64; it failed in seq() ('from' must be a
  # finite number).
  expect_error(
    .prior_allocation_product_density(prior("beta", list(1, .2)), list(.prior_allocation_share(1, .2, 1, 1)),
                                      n_grid = 64L, square = TRUE),
    class = "BayesTools_numerical_unavailable"
  )
})

test_that("plotted densities infinite at a bound hold the probability of their first segments", {

  # Gamma(2, 2) scale, Beta(0.5, 0.5) shares and a gate open with probability
  # 0.3: the SD with two shares (a log singularity at 0) and three, and the
  # variance with one, two and three shares (v^(-1/2) times powers of
  # log(1 / v)). Over the first two spacings of the plotted values, the area
  # under the drawn line is the probability of the region within 5% (each
  # segment as well where the structural route gives exact probabilities; the
  # lattice of three shares against 2e6 Monte Carlo draws). Plotted with a
  # straight segment from the value next to zero to the first equally spaced
  # value, it overstated that probability 1.3 to 23 times. One-share
  # variances without a gate whose limit at 0 is not classified infinite (a
  # uniform share: infinite, unclassified; a Beta(2, 3) share: 8) change as
  # fast within the first spacing, where it overstated the probability 3.1
  # and 1.9 times.
  build <- function(n_shares, square, shape = c(.5, .5), gate = .3){
    share <- .prior_allocation_share(shape[1L], shape[2L], 1, 1)
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior("gamma", list(2, 2)),
      law = list(zero = 1 - gate, terms = list(list(weight = gate, shares = rep(list(share), n_shares)))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  set.seed(1)
  n <- 2e6
  draws <- stats::rgamma(n, 2, 2) * sqrt(stats::rbeta(n, .5, .5) * stats::rbeta(n, .5, .5) * stats::rbeta(n, .5, .5))
  first_segments <- function(density, route, structural, power, name){
    curve <- .prior_linear_density_to_plot_data(density)$density
    x <- curve$x
    y <- curve$y
    probability <- function(lower, upper){
      if(structural){
        return(.prior_density_route_region(route, list(
          intervals = .prior_region_intervals(lower, upper), indicator = function(v) v > lower & v < upper
        ))$probability)
      }
      .3 * mean(draws^power > lower & draws^power < upper)
    }
    k <- max(which(x <= x[1L] + 2 * stats::median(diff(x))))
    area <- (y[-1L] + y[-length(y)]) / 2 * diff(x)
    expect_lt(abs(sum(area[seq_len(k - 1L)]) / probability(x[1L], x[k]) - 1), .05, label = name)
    if(structural){
      ratios <- vapply(seq_len(k - 1L), function(i) area[[i]] / probability(x[i], x[i + 1L]), numeric(1))
      expect_lt(max(abs(ratios - 1)), .05, label = name)
    }
  }
  cases <- list(sd_2 = c(2, 1), sd_3 = c(3, 1), var_1 = c(1, 2), var_2 = c(2, 2), var_3 = c(3, 2),
                var_1_uniform = c(1, 2, 1, 1, 1), var_1_beta_23 = c(1, 2, 2, 3, 1))
  for(name in names(cases)){
    n_shares <- cases[[name]][[1L]]
    power <- cases[[name]][[2L]]
    density <- if(length(cases[[name]]) > 2L){
      build(n_shares, power == 2, cases[[name]][3:4], cases[[name]][[5L]])
    }else{
      build(n_shares, power == 2)
    }
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))
    structural <- !is.null(route) && !identical(route$type, "unknown")
    expect_identical(structural, n_shares < 3L, info = name)
    expect_identical(attr(density, "singular_bounds", exact = TRUE),
                     if(!structural) list(lower = 0, upper = numeric()), info = name)
    first_segments(density, route, structural, power, name)
  }
  # the one-share variances reached by squaring the SD law with
  # posterior_transform(), an 'output_transformation' of the allocation (they
  # drew 2.5 and 1.8 times the probability of the first segment)
  for(shape in list(c(1, 1), c(2, 3))){
    density <- .prior_density_output_transform(build(1, FALSE, shape, 1),
                                               .bt_posterior_transformation("exp_lin", list(a = 0, b = 2)))
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))
    first_segments(density, route, TRUE, 2, paste("squared SD", shape[1L], shape[2L]))
  }

  # the edge values come only at bounds of the complete law: point scales 0.6
  # and 1 times a Beta(1, 0.3) share (k = 3) have poles at 0.6 sqrt(3), inside
  # the support of the second component, and at sqrt(3), the end of the
  # support, which alone gets values
  mixture <- .prior_allocation_product_density(
    prior_mixture(list(prior("point", list(.6)), prior("point", list(1)))),
    list(.prior_allocation_share(1, .3, 3, .8), .prior_allocation_point(2, .2))
  )
  route <- .prior_density_route_from_adaptive(attr(mixture, "adaptive_evaluation", exact = TRUE))
  raw <- seq(0, 1.8, length.out = 200L)
  values <- .prior_linear_density_singular_edge_values(route, mixture, TRUE, raw)
  expect_gt(length(values), 0L)
  expect_true(all(values < sqrt(3) & values > sqrt(3) - 2 * (raw[2L] - raw[1L])))
})

test_that("plotted densities finite at their displayed bounds keep their plot data", {

  # No value is added next to a bound of a density finite there (on the
  # displayed scale: a square root of Beta(0.5, 1) is uniform), and the plot
  # data are those of 48862e58 (BayesTools 0.5.0.9035, equal to development
  # in these paths) bit for bit: hashes of the values recorded there (on
  # Windows, whose arithmetic they were recorded with). Allocated variances
  # take values next to 0 (the previous test), so only the lattice one is here.
  share <- .prior_allocation_share
  gamma <- prior("gamma", list(2, 2))
  lattice <- function(shares, square, zero = 0){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = gamma, law = list(zero = zero, terms = list(list(weight = 1 - zero, shares = shares))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  lin <- function(p) .prior_linear_combination_density(list(x = p), c(x = 1))
  plot_data <- function(density, ...) .prior_linear_density_to_plot_data(density, ...)
  sqrt_display <- list(transformation = "exp_lin", transformation_arguments = list(a = 0, b = .5),
                       transformation_settings = TRUE)
  beta_h1 <- lin(prior("beta", list(.5, 1)))
  halfnormal <- lin(prior("normal", list(0, 1), list(0, Inf)))
  gamma_lin <- lin(gamma)
  route <- .prior_density_route_from_adaptive(attr(beta_h1, "adaptive_evaluation", exact = TRUE))
  raw <- seq(1e-8, 1, length.out = 64L)^2
  expect_gt(length(.prior_linear_density_singular_edge_values(route, beta_h1, TRUE, raw)), 0L)
  expect_identical(.prior_linear_density_singular_edge_values(route, beta_h1, TRUE, raw, "exp_lin",
                                                              list(a = 0, b = .5)), numeric())
  two <- .prior_allocation_share_product(c(2, 3), c(2, 1), 2, 1)
  allocation <- function(...) plot_data(.prior_allocation_product_density(...))
  cases <- list(
    sd_one_22         = list(function() allocation(gamma, list(share(2, 2, 2, 1))), "15ca2303"),
    sd_one_hh         = list(function() allocation(gamma, list(share(.5, .5, 1, 1))), "39b889c9"),
    sd_gated_11       = list(function() allocation(gamma, list(.prior_allocation_point(0, .3), share(1, 1, 1, .7))),
                             "07ba678b"),
    sd_two_finite     = list(function() allocation(gamma, list(two)), "07aad342"),
    sd_halfnormal     = list(function() allocation(prior("normal", list(0, 1), list(0, Inf)), list(share(1, 2, 2, 1))),
                             "08f17f37"),
    sd_uniform_23     = list(function() allocation(prior("uniform", list(1, 2)), list(share(2, 3, 1, 1))), "40a3a162"),
    sd_uniform_11     = list(function() allocation(prior("uniform", list(1, 2)), list(share(1, 1, 1, 1))), "7eee4688"),
    sd_three_22       = list(function() plot_data(lattice(rep(list(share(2, 2, 1, 1)), 3), FALSE)), "4abb19d7"),
    var_three_22      = list(function() plot_data(lattice(rep(list(share(2, 2, 1, 1)), 3), TRUE, zero = .3)), "57c023bc"),
    sqrt_beta         = list(function() do.call(plot_data, c(list(beta_h1, n_points = 64L, x_range = c(1e-4, 1)),
                                                             sqrt_display)), "5f249bf1"),
    sqrt_gamma        = list(function() do.call(plot_data, c(list(gamma_lin, n_points = 64L, x_range = c(0, 2)),
                                                             sqrt_display)), "6549273c"),
    exp_gamma         = list(function() plot_data(gamma_lin, transformation = "exp", transformation_settings = TRUE),
                             "7a045ae1"),
    tanh_normal       = list(function() plot_data(lin(prior("normal", list(0, 1))), transformation = "tanh",
                                                  transformation_settings = TRUE), "67e153ca"),
    truncated         = list(function() plot_data(halfnormal), "0c4409b7"),
    truncated_range   = list(function() plot_data(halfnormal, n_points = 64L, x_range = c(-1, 3)), "4fa72b02"),
    mixture           = list(function() plot_data(lin(prior_mixture(list(prior("normal", list(0, 1)),
                                                                         prior("normal", list(3, .5)))))),
                             "2ddf5e26"),
    mixture_truncated = list(function() plot_data(lin(prior_mixture(list(prior("normal", list(0, 1), list(0, Inf)),
                                                                         prior("gamma", list(3, 2)))))),
                             "4074e569"),
    spike_and_slab    = list(function() plot_data(lin(prior_spike_and_slab(prior("normal", list(0, 1))))),
                             "126c62ad"),
    spike_and_slab_tr = list(function() plot_data(lin(prior_spike_and_slab(prior("normal", list(0, 1), list(0, Inf))))),
                             "14d6e570"),
    two_terms         = list(function() plot_data(.prior_linear_combination_density(
      list(a = prior("normal", list(0, 1), list(0, Inf)), b = prior("gamma", list(2, 2))), c(a = 1, b = 1))),
      "5d9084e7")
  )
  windows <- identical(.Platform$OS.type, "windows")
  hash <- function(data) .prior_density_ordinate_numeric_hash(unlist(lapply(data, function(part){
    c(part$x, part$y, attr(part, "x_range"), attr(part, "y_range"))
  })))
  for(name in names(cases)){
    data <- cases[[name]][[1L]]()
    expect_true(length(data$density$x) > 1L, info = name)
    if(windows){
      expect_identical(hash(data), cases[[name]][[2L]], info = name)
    }
  }

  # U(1, 2) sqrt(U(0, 1)) on [0, 2] with 64 values: 48862e58 drew 61 values
  # and warned of the end 2, whose density was unavailable; its limit 0 is
  # now the value at 2, so the equally spaced grid takes one value more, and
  # the vertex of the parabola at the peak 1 (one unit in the last place
  # below it) is read as the corner 1, with the height 1
  uniform <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(share(1, 1, 1, 1)))
  uniform_route <- .prior_density_route_from_adaptive(attr(uniform, "adaptive_evaluation", exact = TRUE))
  expect_identical(.prior_linear_density_singular_edge_values(uniform_route, uniform, TRUE,
                                                              seq(0, 2, length.out = 64L)), numeric())
  expect_identical(.prior_density_route_density(uniform_route, 2), 0)
  curve <- expect_silent(.prior_linear_density_to_plot_data(uniform, n_points = 64, x_range = c(0, 2)))$density
  peak <- which.min(abs(curve$x - 1))
  expect_lt(abs(curve$x[peak] - 1), 1e-12)
  expect_lt(abs(curve$y[peak] - 1), 1e-10)
  expect_identical(utils::tail(curve$x, 1L), 2)
  expect_identical(utils::tail(curve$y, 1L), 0)
  if(windows){
    expect_length(curve$x, 63L)
  }
})

test_that("plots next to a singular bound without positive displayed distances keep their values", {

  # The square root of Beta(1/4, 1) on the source range [-10, 1] with 2, 5 or
  # 10 values has one finite displayed value, and tanh(19 sqrt(S)),
  # S ~ Beta(2, 1/2), on [0, 19] displays its singular end 19 as tanh(19) = 1,
  # as it does the values next to it: both failed with an unclassed error
  # (a missing median spacing, a zero first distance); the square root of the
  # negative part of the range warns
  root <- .prior_linear_combination_density(list(x = prior("beta", list(.25, 1))), c(x = 1))
  for(n in c(2L, 5L, 10L)){
    expect_warning(plotted <- plot(root, plot_type = "ggplot", n_points = n, xlim = c(-10, 1),
                                   transformation = "exp_lin", transformation_arguments = list(a = 0, b = .5)),
                   "NaNs produced", fixed = TRUE)
    expect_s3_class(plotted, "ggplot")
  }
  saturated <- .prior_allocation_product_density(prior("point", list(19)), list(.prior_allocation_share(2, .5, 1, 1)))
  for(n in c(64L, 1000L)){
    expect_s3_class(plot(saturated, plot_type = "ggplot", n_points = n, xlim = c(0, 19), transformation = "tanh"), "ggplot")
  }
})

test_that("lattice grids of three shares stay inside their support and reach their tail", {

  # Three shares of a point scale 1 end at 1. Beta(3, 1) shares have
  # -2 log(SD) ~ Gamma(3, 3) (each -log(S_i) ~ Exp(3)): the heights within 64
  # lattice steps of the end are within 1e-2 of the closed form, and the
  # probability above the last value is within tail_prob / 2 (the quantile of
  # the coarse lattice placed the range past the end of the support).
  # Beta(2, 0.2) shares have the density ~ (1 - x)^(-0.4) at the end, which
  # the grid declares, against an independent quadrature of the density of
  # the sum of the three deficits -log(S_i) / 2 (each ~ v^(-0.8) at 0,
  # removed by the substitutions v = r^5 and v = r^2.5). A mixture of point
  # scales 1 and 1.02 ends at 1.02 and builds (a negative index into the
  # deficit masses failed there).
  share <- .prior_allocation_share
  lattice <- function(scale, shares, square){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = scale, law = list(zero = 0, terms = list(list(weight = 1, shares = shares))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  point <- prior("point", list(1))
  for(square in c(FALSE, TRUE)){
    # -m log(x) ~ Gamma(3, 3); within 64 steps of 1/512 of the end on the
    # lattice of log(SD)
    m <- if(square) 1 else 2
    density <- lattice(point, rep(list(share(3, 1, 1, 1)), 3), square)
    x <- density$density$x
    expect_true(all(x < 1), label = square)
    reference <- stats::dgamma(-m * log(x), 3, 3) * m / x
    near <- x > exp(-(2 / m) / 8)
    expect_gt(sum(near), 64L, label = square)
    expect_lt(max(abs(density$density$y[near] / reference[near] - 1)), 1e-2, label = square)
    above <- stats::pgamma(-m * log(max(x)), 3, 3)
    expect_lt(above, .prior_linear_density_tail_prob() / 2, label = square)
    expect_gt(above, .prior_linear_density_tail_prob() / 1000, label = square)
    expect_null(attr(density, "singular_bounds", exact = TRUE), label = square)
  }

  singular <- lattice(point, rep(list(share(2, .2, 1, 1)), 3), FALSE)
  expect_identical(attr(singular, "singular_bounds", exact = TRUE), list(lower = numeric(), upper = 1))
  x <- singular$density$x
  expect_true(all(x < 1))
  expect_gt(max(x), 1 - 1e-6)
  deficit <- function(v) 2 * exp(-4 * v) * (-expm1(-2 * v))^(-.8) / beta(2, .2)
  substituted <- function(f, upper, power){
    stats::integrate(function(r) f(r^power) * power * r^(power - 1), 0, upper^(1 / power), rel.tol = 1e-10,
                     subdivisions = 1000L)$value
  }
  two <- function(u) vapply(u, function(w) 2 * substituted(function(t) deficit(t) * deficit(w - t), w / 2, 5),
                            numeric(1))
  three <- function(d) substituted(function(u) two(u) * deficit(d - u), d / 2, 2.5) +
    substituted(function(r) two(d - r) * deficit(r), d / 2, 5)
  for(target in c(1 - 1e-3, 1 - 1e-6)){
    value <- x[which.min(abs(x - target))]
    expect_lt(abs(singular$density$y[x == value] / (three(-log(value)) / value) - 1), 1e-2, label = value)
  }

  mixture <- lattice(prior_mixture(list(prior("point", list(1)), prior("point", list(1.02)))),
                     rep(list(share(2, .2, 1, 1)), 3), FALSE)
  expect_identical(attr(mixture, "singular_bounds", exact = TRUE)$upper, 1.02)
  expect_true(all(mixture$density$x < 1.02))
})

test_that("a lattice grid singular at a bound is mapped knot by knot or refused", {

  # The SD of a Gamma(2, 2) scale with three Beta(1/2, 1/2) shares and a gate
  # 0.3 has a lattice grid that declares its singular end 0. Its square,
  # whose derivative at 0 is 0, is refused with a classed condition at every
  # grid size (it drew 4746 times its mass at n_grid = 400 and was refused by
  # accident at 1024); lin, exp, tanh and exp_lin with b = 1 (whose derivative
  # at 0 is exp(a); it was refused) map the knots and declare the image of 0,
  # the upper bound under the decreasing lin(0, -2), and draw their mass
  # within 2% (lin and exp were refused at most grid sizes and drew up to 2.1
  # times it). Without a singular bound (Beta(2, 1) shares) the square is drawn
  # from the grid as before.
  lattice <- function(n_grid, shape){
    share <- .prior_allocation_share(shape[1L], shape[2L], 1, 1)
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior("gamma", list(2, 2)),
      law = list(zero = .7, terms = list(list(weight = .3, shares = rep(list(share), 3L)))),
      n_grid = n_grid, tail_prob = .prior_linear_density_tail_prob(), square = FALSE, what = "test")
  }
  posterior <- function(density){
    draws <- structure(seq(.01, 3, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
    posterior_metadata(draws, "prior_density") <- density
    posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
    posterior_metadata(draws, "support") <- posterior_support_attribute(c(.01, 3))
    draws
  }
  for(n_grid in c(400L, 1024L)){
    expect_error(posterior_transform(posterior(lattice(n_grid, c(.5, .5))), "exp_lin", list(a = 0, b = 2)),
                 class = "BayesTools_transformation_domain", label = n_grid)
  }
  # the refusal names only the bounds where the derivative fails: a unit scale
  # with three Beta(1/4, 1/4) shares is singular at 0 and 1, and the square's
  # derivative is 0 at 0 and 2 at 1 (both were named)
  share <- .prior_allocation_share(.25, .25, 1, 1)
  both_ends <- .bt_parameter_prior_density_multiplier_measure(
    source_prior = prior("point", list(1)), law = list(zero = 0, terms = list(list(weight = 1, shares = rep(list(share), 3L)))),
    n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = FALSE, what = "test")
  expect_identical(attr(both_ends, "singular_bounds", exact = TRUE), list(lower = 0, upper = 1))
  expect_error(posterior_transform(posterior(both_ends), "exp_lin", list(a = 0, b = 2)),
               "is singular at 0, where", fixed = TRUE, class = "BayesTools_transformation_domain")
  singular <- lattice(1024L, c(.5, .5))
  for(map in list(list("lin", list(a = .1, b = 2), list(lower = .1, upper = numeric())),
                  list("exp", NULL, list(lower = 1, upper = numeric())),
                  list("tanh", NULL, list(lower = 0, upper = numeric())),
                  list("exp_lin", list(a = 0, b = 1), list(lower = 0, upper = numeric())),
                  list("exp_lin", list(a = log(2), b = 1), list(lower = 0, upper = numeric())),
                  list("lin", list(a = 0, b = -2), list(lower = numeric(), upper = 0)))){
    out <- .prior_density_output_transform(singular, .bt_posterior_transformation(map[[1L]], map[[2L]]))
    expect_identical(attr(out, "singular_bounds", exact = TRUE), map[[3L]], label = map[[1L]])
    curve <- .prior_linear_density_to_plot_data(out)$density
    area <- sum((curve$y[-1L] + curve$y[-length(curve$y)]) / 2 * diff(curve$x))
    expect_lt(abs(area / out$density$mass - 1), .02, label = map[[1L]])
  }
  plain <- lattice(1024L, c(2, 1))
  expect_null(attr(plain, "singular_bounds", exact = TRUE))
  squared <- .prior_density_output_transform(plain, .bt_posterior_transformation("exp_lin", list(a = 0, b = 2)))
  expect_gt(length(squared$density$x), 100L)
  expect_lt(abs(max(squared$density$x) / max(plain$density$x)^2 - 1), 1e-12)
})
