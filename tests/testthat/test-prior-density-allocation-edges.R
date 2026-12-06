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

# The doubles one unit in the last place below and above a positive normal x.
adjacent_doubles <- function(x){

  exponent <- floor(log2(x))
  spacing <- 2^(exponent - 52)
  c(x - if(x == 2^exponent) spacing / 2 else spacing, x + spacing)
}

test_that("an ordinate at the exact image of a truncation bound of the scale prior is its one-sided limit", {

  # X = T sqrt(S), T ~ U(1, 2), S ~ Beta(a, b): the image of the bound 1 of T
  # at the end 1 of S is the SD 1, inside the support, where the density is
  # continuous; the image of the bound 2 is the end 2 of the support, where
  # its limit is 0. f(x) = int_{x^2 / 4}^{min(1, x^2)} f_S(s) / sqrt(s) ds
  # = B(a - 1/2, b) / B(a, b) (I_{min(1, x^2)}(a - 1/2, b) - I_{x^2 / 4}(a - 1/2, b)),
  # and the variance X^2 has the density f(sqrt(v)) / (2 sqrt(v)) (at 1 and 4).
  # Since #160 these ordinates were refused (the image of the bound 1 within
  # its rounding of the share's end; the limit at an end of the support not
  # classified). The doubles next to them stay refused: the side of the jump
  # of the integrand at the image is not resolved there.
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
      for(neighbour in adjacent_doubles(x)){
        ordinate <- prior_density_ordinate(density, neighbour)
        expect_false(ordinate$exact, label = paste(label, neighbour))
        expect_match(prior_ordinate_status(density, neighbour)$reason, "image of a truncation bound of the scale prior",
                     fixed = TRUE, label = paste(label, neighbour))
      }
    }
  }

  # the product of two shares S_1 S_2 (the law of log(S_1 S_2)) with k = 4:
  # the SD 2 (variance 4) is the image of the bound 1 at the end of the law
  # and the SD 4 (variance 16) the end of the support. f(x) =
  # int f_P(p) / sqrt(k p) dp over p in [x^2 / (4 k), min(1, x^2 / k)], by
  # integrate() over S_1 (with 1 - S_1 = t^(1 / b_1), which removes its
  # power at 1) of the closed form over S_2; exp(2 log(4)), one unit in the
  # last place below 16, is not the end of the variance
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
        for(neighbour in adjacent_doubles(x)){
          expect_false(prior_density_ordinate(density, neighbour)$exact, label = paste(label, neighbour))
        }
      }
    }
  }

  # a gate scales the limit; a point hypothesis at the image uses it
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
  expect_error(hypothesis_BF(draws, hypothesis = "x = 0.99999999999999989", parameter = "x"),
               class = "BayesTools_inexact_ordinate")

  # an image whose limit is not established stays refused: a scale prior
  # Beta(2, 0.5) and a share Beta(1, 0.5), both infinite at the corner 1
  singular <- .prior_allocation_product_density(prior("beta", list(2, .5)), list(.prior_allocation_share(1, .5, 1, 1)))
  ordinate <- prior_density_ordinate(singular, 1)
  expect_false(ordinate$exact)
  expect_identical(ordinate$behavior, "unknown")
  expect_match(ordinate$reason, "are both infinite or not classified", fixed = TRUE)
})
