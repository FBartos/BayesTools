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

test_that("plotted densities infinite at a bound hold the probability of their first segments", {

  # Gamma(2, 2) scale, Beta(0.5, 0.5) shares and a gate open with probability
  # 0.3: the SD with two shares (a log singularity at 0) and three, and the
  # variance with one, two and three shares (v^(-1/2) times powers of
  # log(1 / v)). Over the first two spacings of the plotted values, the area
  # under the drawn line is the probability of the region within 5% (each
  # segment as well where the structural route gives exact probabilities; the
  # lattice of three shares against 2e6 Monte Carlo draws). Plotted with a
  # straight segment from the value next to zero to the first equally spaced
  # value, it overstated that probability 1.3 to 23 times.
  share <- .prior_allocation_share(.5, .5, 1, 1)
  build <- function(n_shares, square){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior("gamma", list(2, 2)),
      law = list(zero = .7, terms = list(list(weight = .3, shares = rep(list(share), n_shares)))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  set.seed(1)
  n <- 2e6
  draws <- stats::rgamma(n, 2, 2) * sqrt(stats::rbeta(n, .5, .5) * stats::rbeta(n, .5, .5) * stats::rbeta(n, .5, .5))
  cases <- list(sd_2 = c(2, 1), sd_3 = c(3, 1), var_1 = c(1, 2), var_2 = c(2, 2), var_3 = c(3, 2))
  for(name in names(cases)){
    n_shares <- cases[[name]][[1L]]
    power <- cases[[name]][[2L]]
    density <- build(n_shares, power == 2)
    curve <- .prior_linear_density_to_plot_data(density)$density
    x <- curve$x
    y <- curve$y
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))
    structural <- !is.null(route) && !identical(route$type, "unknown")
    expect_identical(structural, n_shares < 3L, info = name)
    expect_identical(attr(density, "singular_bounds", exact = TRUE),
                     if(!structural) list(lower = 0, upper = numeric()), info = name)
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
})

test_that("plotted allocation densities finite at their bounds keep their plotted values", {

  # No value is added next to a bound of a density finite there, and the plot
  # data are those of 48862e58 (BayesTools 0.5.0.9035) bit for bit: hashes of
  # the hexadecimal values recorded there (on Windows, whose arithmetic they
  # were recorded with).
  share <- .prior_allocation_share
  gamma <- prior("gamma", list(2, 2))
  lattice <- function(shares, square, zero = 0){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = gamma, law = list(zero = zero, terms = list(list(weight = 1 - zero, shares = shares))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  two <- .prior_allocation_share_product(c(2, 3), c(2, 1), 2, 1)
  cases <- list(
    sd_one_22      = list(function() .prior_allocation_product_density(gamma, list(share(2, 2, 2, 1))), "15ca2303"),
    var_one_22     = list(function() .prior_allocation_product_density(gamma, list(share(2, 2, 2, 1)), square = TRUE), "1c999201"),
    sd_one_hh      = list(function() .prior_allocation_product_density(gamma, list(share(.5, .5, 1, 1))), "39b889c9"),
    sd_gated_11    = list(function() .prior_allocation_product_density(gamma, list(.prior_allocation_point(0, .3), share(1, 1, 1, .7))), "07ba678b"),
    sd_two_finite  = list(function() .prior_allocation_product_density(gamma, list(two)), "07aad342"),
    var_two_finite = list(function() .prior_allocation_product_density(gamma, list(two), square = TRUE), "06521dfc"),
    sd_halfnormal  = list(function() .prior_allocation_product_density(prior("normal", list(0, 1), list(0, Inf)), list(share(1, 2, 2, 1))), "08f17f37"),
    sd_uniform_23  = list(function() .prior_allocation_product_density(prior("uniform", list(1, 2)), list(share(2, 3, 1, 1))), "40a3a162"),
    sd_three_22    = list(function() lattice(rep(list(share(2, 2, 1, 1)), 3), FALSE), "4abb19d7"),
    var_three_22   = list(function() lattice(rep(list(share(2, 2, 1, 1)), 3), TRUE, zero = .3), "57c023bc")
  )
  windows <- identical(.Platform$OS.type, "windows")
  for(name in names(cases)){
    density <- cases[[name]][[1L]]()
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))
    structural <- !is.null(route) && !identical(route$type, "unknown")
    expect_null(attr(density, "singular_bounds", exact = TRUE), info = name)
    raw <- seq(0, 10, length.out = 200L)
    expect_identical(.prior_linear_density_singular_edge_values(route, density, structural, raw), numeric(),
                     info = name)
    plot_data <- .prior_linear_density_to_plot_data(density)
    if(windows){
      values <- unlist(lapply(plot_data, function(part){
        c(part$x, part$y, attr(part, "x_range"), attr(part, "y_range"))
      }))
      expect_identical(.prior_density_ordinate_numeric_hash(values), cases[[name]][[2L]], info = name)
    }
  }
})
