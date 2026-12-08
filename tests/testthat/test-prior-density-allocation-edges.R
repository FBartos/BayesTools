skip_if_not_test_profile("unit")

test_that("the stored grid of an allocation product holds its route densities and marks the certified ones", {

  # The continuous part of an allocated SD or variance is stored on its
  # display grid with y * mass the route density at each stored x, without a
  # rescaling, and 'certified' marks the values that meet the acceptance
  # criterion of the public exact ordinate (a relative error estimate of at
  # most 1e-4, .prior_linear_density_refinement_tolerance()): there the
  # public ordinate is exact and agrees with the stored value to that
  # tolerance. The other values are display estimates (an infinite ordinate
  # leaves the grid; a refused one stores the plotted estimate). Before, the
  # grid was rescaled by its rectangle sum on the linear grid, so where the
  # density is infinite at zero the stored heights were 0.86 (two-share SD,
  # Dirichlet(0.5, 0.5) twice) and 0.69, 0.38 and 0.12 (one-share variances,
  # Beta(5, 5), Beta(1, 1), Beta(0.5, 0.5)) of the exact ones; and the grid
  # did not say which values were certified. A variance value is reached
  # from the SD through its square root, and only a value whose root is a
  # double (decided by error-free arithmetic) can be certified: the others
  # store display estimates, which agree with the public ordinate where it is
  # exact (its bound over the rounding of the root shows it).
  tolerance <- .prior_linear_density_refinement_tolerance()$relative
  root_is_double <- function(x){
    vapply(x, function(v) identical(.prior_exact_double(.prior_exact_sqrt(.prior_exact_number(v)))$status, "exact"),
           logical(1))
  }
  expect_identical(tolerance, 1e-4)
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
    certified <- density$density$certified
    expect_true(is.logical(certified) && length(certified) == length(x) && !anyNA(certified), info = info)
    expect_true(all(is.finite(height)), info = info)
    if(square){
      expect_false(any(certified & !root_is_double(x)), label = info)
    }else{
      expect_gt(sum(certified), length(x) - 3L, label = info)
    }
    expect_stored_grid_coverage(density, info)
    # every value of one-share grids and of one two-share grid (the
    # certified ones), a spread of values (the first ones among them) of the
    # other two-share grids, whose ordinates take 0.15 s each
    checked <- if(startsWith(name, "one") || identical(info, "two_15 FALSE 0")) seq_along(x) else
      sort(unique(c(1:3, round(seq(1, length(x), length.out = 8)))))
    route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation"))
    for(i in checked){
      ordinate <- prior_density_ordinate(density, x[i])
      if(certified[i]){
        label <- paste(info, x[i])
        expect_true(ordinate$exact, label = label)
        if(identical(ordinate$log_density, -Inf)){
          expect_identical(height[i], 0, label = label)
        }else{
          expect_lt(abs(height[i] / exp(ordinate$log_density) - 1), tolerance, label = label)
        }
      }else if(square && isTRUE(ordinate$exact) && is.finite(ordinate$log_density)){
        expect_lt(abs(height[i] / exp(ordinate$log_density) - 1), tolerance, label = paste(info, x[i]))
      }else{
        expect_identical(height[i], .prior_density_route_density(route, x[i]), label = paste(info, x[i]))
      }
    }
  }
})

test_that("a stored display value at the reviewer's upper-tail knot and its exact ordinate are right to the tolerance", {

  # Gamma(7, 20) truncated to [0.13, 0.41] times sqrt(3 S_1 S_2), shares
  # Beta(1.025, 2.2) and Beta(20, 0.15), squared: at its last stored value
  # 0.50393255924863423 the stored height and the public exact ordinate
  # differed by 1.8e-8 relative, both within the tolerance 1e-4 of exact
  # ordinates of the value 8.0243011240700258e-8 of a 65-digit integration
  # (mpmath; the reviewer's high-precision.py,
  # .work/tmp/alloc-edges/review1). The variance reaches the SD through a
  # square root that is no double, so the stored value is a display estimate,
  # not certified; it and the public exact ordinate agree with the reference
  # and with each other to the tolerance. The grid's last value is rounded
  # differently on macOS arm64; the density's logarithmic slope there is about
  # 6.4e3, so a shift of 1e-10 moves the reference by at most 1e-6 relative.
  reference <- 8.0243011240700258e-8
  density <- .prior_allocation_product_density(
    prior("gamma", list(7, 20), list(.13, .41)),
    list(.prior_allocation_share_product(c(1.025, 20), c(2.2, .15), 3, 1)), square = TRUE, tail_prob = .001)
  knot <- length(density$density$x)
  expect_lt(abs(density$density$x[knot] - 0.50393255924863423), 1e-10)
  expect_false(density$density$certified[knot])
  stored <- density$density$y[knot] * density$density$mass
  expect_lt(abs(stored / reference - 1), 1e-4)
  ordinate <- prior_density_ordinate(density, density$density$x[knot])
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / reference - 1), 1e-4)
  expect_lt(abs(stored / exp(ordinate$log_density) - 1), 1e-4)
})

# The density of V = 3 T^2 S_1 S_2, T ~ Beta(2, 0.49), shares Beta(2, 1) and
# Beta(3, 1), independent of the package: P = S_1 S_2 has the density
# 6 p (1 - p), so f(v) = int_{sqrt(v/3)}^1 f_P(v / (3 t^2)) / (3 t^2) f_T(t) dt,
# integrated in u with 1 - t = (1 - sqrt(v/3)) u^(1/0.49), which removes the
# singularity of f_T at 1; it agrees with a 50-digit mpmath integration
# (.work/tmp/alloc-edges/fix1/item7/hp_beta049.py) to 1.1e-10 relative at the
# three values of the test below.
beta049_variance_density <- function(v){
  span <- 1 - sqrt(v / 3)
  integrand <- function(u){
    t <- 1 - span * u^(1 / .49)
    p <- v / (3 * t^2)
    6 * p * (1 - p) / (3 * t^2) * t * span^.49 / (.49 * beta(2, .49))
  }
  stats::integrate(integrand, 0, 1, rel.tol = 1e-12)$value
}

test_that("stored display estimates whose ordinates are refused are marked and agree with an independent value", {

  # The reviewer's case (.work/tmp/alloc-edges/review1): the variance
  # V = 3 T^2 S_1 S_2 of a Beta(2, 0.49) scale T with shares Beta(2, 1) and
  # Beta(3, 1), at the three stored values whose public ordinates are refused,
  # through the route's certification and the stored-grid helper (the
  # evaluation budget of the full grid, n_grid = 1024; the reviewer's
  # display-fast.R, review2/probes-sol). The stored heights are display
  # estimates, marked so, within the plotting resolution 1e-3 of the
  # independent reference (measured 8.9e-12, 1.5e-9 and 3.3e-6). The whole
  # grid against the same reference is in the certification lane
  # (test-certification-density-kernels.R).
  route <- .prior_density_route_allocation_product(list(
    source_prior = prior("beta", list(2, .49)),
    multipliers = list(.prior_allocation_share_product(c(2, 3), c(1, 1), 3, 1)), n_grid = 1024L, tail_prob = .001,
    output_transformation = "exp_lin", output_transformation_arguments = list(a = 0, b = 2)
  ))
  values <- c(0.011764703970855141, 0.99999983752268695, 2.9999995125680607)
  heights <- .prior_density_route_density(route, values, certify = TRUE)
  certified <- attr(heights, "certified")
  for(i in seq_along(values)){
    label <- paste("at", values[i])
    stored <- .prior_allocation_stored_grid(route, values[i], as.numeric(heights)[i], certified[i], 1)
    expect_identical(stored$x, values[i], label = label)
    expect_false(stored$certified, label = label)
    expect_lt(abs(stored$y / beta049_variance_density(values[i]) - 1), 1e-3, label = label)
    ordinate <- .prior_density_route_ordinate(route, values[i])
    expect_false(ordinate$exact, label = label)
    expect_true(is.na(ordinate$log_density), label = label)
    expect_true(is.character(ordinate$reason) && nzchar(ordinate$reason), label = label)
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
  # classified). The doubles next to these exact images are on a known side
  # (ddc59a00 refused them). Next to the interior image the SD is served from
  # its side (exact; within 1e-6 of the reference, 2e-8 next to the singular
  # end of a Beta(1, 0.5) share). The variance there is reached through the
  # rounded square root, whose interval lies within D_min of the corner, a
  # structural point of the numerical leaf, so it is refused (e7bc232b served
  # it from three values of the density, which do not bound it across the
  # corner; development refused it). Beyond the end of the support the density is an
  # exact zero; just inside it, where the density is below 1e-6, a neighbour
  # is exact and right (to 1e-12 absolute) or refused by its quadrature's
  # relative error check or the rounded inverse.
  expect_neighbour <- function(density, neighbour, reference, served, outside, label){
    ordinate <- prior_density_ordinate(density, neighbour)
    if(served || outside){
      expect_true(ordinate$exact, label = label)
    }
    if(outside){
      expect_identical(ordinate$log_density, -Inf, label = label)
    }else if(isTRUE(ordinate$exact)){
      if(reference > 1e-6){
        expect_lt(abs(exp(ordinate$log_density) / reference - 1), 1e-6, label = label)
      }else{
        expect_lt(abs(exp(ordinate$log_density) - reference), 1e-12, label = label)
      }
    }else{
      expect_match(ordinate$reason, "rejected by its diagnostics|reaches the source only after rounding", label = label)
    }
  }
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
        value <- if(square) sqrt(neighbour) else neighbour
        expect_neighbour(density, neighbour, reference(value, shape[1], shape[2]) / (if(square) 2 * value else 1),
                         sd == 1 && !square, sd == 2 && neighbour > x, paste(label, neighbour))
        if(square && sd == 1){
          expect_false(prior_density_ordinate(density, neighbour)$exact, label = paste(label, neighbour))
        }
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
          value <- if(square) sqrt(neighbour) else neighbour
          expect_neighbour(density, neighbour, two_reference(value, case$alpha, case$beta, 4) / (if(square) 2 * value else 1),
                           sd == 2 && !square, sd == 4 && neighbour > x,
                           paste(label, neighbour))
          if(square && sd == 2){
            expect_false(prior_density_ordinate(density, neighbour)$exact, label = paste(label, neighbour))
          }
        }
      }
    }
  }

  # a gate scales the limit; point hypotheses at the image and next to it use
  # their ordinates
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
  near <- hypothesis_BF(draws, hypothesis = "x = 0.99999999999999989", parameter = "x", include_densities = TRUE)
  expect_lt(abs(near$prior_density / reference(1 - 2^-53, 2, 3) - 1), 1e-10)

  # an image whose limit is not established stays refused: a scale prior
  # Beta(2, 0.5) and a share Beta(1, 0.5), both infinite at the corner 1
  singular <- .prior_allocation_product_density(prior("beta", list(2, .5)), list(.prior_allocation_share(1, .5, 1, 1)))
  ordinate <- prior_density_ordinate(singular, 1)
  expect_false(ordinate$exact)
  expect_identical(ordinate$behavior, "unknown")
  expect_match(ordinate$reason, "are both infinite or not classified", fixed = TRUE)
})

# The density of T sqrt(S), T ~ U(1, 2), S ~ Beta(a, b), from its closed form
# (as in the test above), and of T sqrt(k S) and its square from it.
uniform_share_sd <- function(x, a, b){
  if(x <= 0 || x >= 2) return(0)
  beta(a - .5, b) / beta(a, b) *
    (stats::pbeta(min(1, x^2), a - .5, b) - stats::pbeta(x^2 / 4, a - .5, b))
}
uniform_share_density <- function(x, a, b, k, square){
  if(square) uniform_share_sd(sqrt(x / k), a, b) / (2 * sqrt(k * x)) else uniform_share_sd(x / sqrt(k), a, b) / sqrt(k)
}

# The reason of an ordinate ("" for a regular exact one, whose reason is NULL).
reason_of <- function(ordinate) if(is.null(ordinate$reason)) "" else ordinate$reason

# An ordinate that is exact must be the reference: within 1e-10 relative,
# or zero where the reference is.
expect_exact_ordinate_right <- function(ordinate, reference, label){
  if(!isTRUE(ordinate$exact)) return(invisible())
  if(reference == 0){
    expect_identical(ordinate$log_density, -Inf, label = label)
  }else{
    expect_lt(abs(exp(ordinate$log_density) / reference - 1), 1e-10, label = label)
  }
}

test_that("the images of the scale prior's bounds are taken in the units of the quantity", {

  # T ~ U(q, 2 q) times sqrt(k S), S ~ Beta(2, 3): the SD corners are q sqrt(k)
  # and 2 q sqrt(k), the variance corners q^2 k and 4 q^2 k, each the image
  # of a bound of T at the end 1 of S (the lower one inside the support, the
  # upper one its end). An image that is a double is exact; an image that no
  # double is (sqrt(3), 1.1^2) refuses its nearest double and the doubles
  # next to it. Before, the variance corner was the rounded square of the SD
  # corner: for k = 3 the exact variance corners 3 and 12 were refused and
  # the doubles below them were taken as corners (an exact zero at
  # 11.999999999999998, inside the support).
  for(case in list(c(q = 1, k = 3), c(q = 1, k = 2.25), c(q = 1.1, k = 1))){
    q <- case[["q"]]
    k <- case[["k"]]
    scale <- prior("uniform", list(q, 2 * q))
    for(square in c(FALSE, TRUE)){
      density <- .prior_allocation_product_density(scale, list(.prior_allocation_share(2, 3, k, 1)), square = square)
      reference <- function(x) uniform_share_density(x / if(square) q^2 else q, 2, 3, k, square) / if(square) q^2 else q
      corners <- if(square) c(q^2 * k, 4 * q^2 * k) else c(q * sqrt(k), 2 * q * sqrt(k))
      exact_image <- if(square) q == 1 else k == 2.25 || k == 1
      for(corner in corners){
        label <- paste("q", q, "k", k, "square", square, "corner", corner)
        values <- c(adjacent_doubles(corner)[1L], corner, adjacent_doubles(corner)[2L])
        ordinates <- lapply(values, function(x) prior_density_ordinate(density, x))
        if(exact_image){
          expect_true(ordinates[[2L]]$exact, label = label)
        }else{
          for(i in 1:3){
            expect_false(ordinates[[i]]$exact, label = paste(label, values[i]))
            expect_match(reason_of(ordinates[[i]]), "image of a truncation bound of the scale prior", fixed = TRUE,
                         label = paste(label, values[i]))
          }
        }
        for(i in 1:3){
          expect_exact_ordinate_right(ordinates[[i]], reference(values[i]), paste(label, values[i]))
        }
      }
    }
  }
})

test_that("an image of a truncation bound is classified from both sides of the complete law", {

  # T ~ U(1, 2) with the multipliers 0 (probability 0.5), 1 (0.25) and
  # sqrt(S), S ~ U(0, 1) (0.25): the SD has the piece T, which starts at 1,
  # and T sqrt(S), continuous at 1 with the density
  # int_1^2 2 / t^2 dt = 1 there, so its density has the left limit 0.25 and
  # the right limit 0.5 at 1 and the limit 0.25 from inside at the end 2; the
  # variance halves them at 1 and has 0.25 / 4 at 4. A jump inside the
  # support has no ordinate: it is refused with a numerical condition that
  # names it. Before, the squared law under posterior_transform() lost the
  # check of its mixture's components and was exact 0.25 at
  # 0.99999999999999989, where the density is 0.125.
  scale <- prior("uniform", list(1, 2))
  multipliers <- list(.prior_allocation_point(0, .5), .prior_allocation_point(1, .25),
                      .prior_allocation_share(1, 1, 1, .25))
  sd_density <- .prior_allocation_product_density(scale, multipliers)
  draws <- structure(seq(.02, 1.98, length.out = 257), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- sd_density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, 2))
  squared <- posterior_transform(draws, "exp_lin", list(a = 0, b = 2))
  tripled <- posterior_transform(draws, "lin", list(a = 0, b = 3))
  laws <- list(
    sd         = list(density = sd_density, jump = 1, end = 2, limits = c(.25, .5, .25)),
    variance   = list(density = .prior_allocation_product_density(scale, multipliers, square = TRUE),
                      jump = 1, end = 4, limits = c(.125, .25, .0625)),
    transform2 = list(density = posterior_metadata(squared, "prior_density"), jump = 1, end = 4,
                      limits = c(.125, .25, .0625)),
    transform3 = list(density = posterior_metadata(tripled, "prior_density"), jump = 3, end = 6,
                      limits = c(.25, .5, .25) / 3)
  )
  for(name in names(laws)){
    law <- laws[[name]]
    below <- adjacent_doubles(law$jump)[1L]
    above <- adjacent_doubles(law$jump)[2L]
    ordinate <- prior_density_ordinate(law$density, law$jump)
    expect_false(ordinate$exact, label = name)
    expect_identical(ordinate$behavior, "unknown", label = name)
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_condition")
    expect_match(reason_of(ordinate), paste0("jumps at the requested value.*the limit ", format(signif(law$limits[1L], 6L)),
                                         " below and the limit ", format(signif(law$limits[2L], 6L)), " above"),
                 label = name)
    expect_identical(prior_ordinate_status(law$density, law$jump)$condition, "BayesTools_inexact_ordinate")
    expect_exact_ordinate_right(prior_density_ordinate(law$density, below), law$limits[1L], paste(name, below))
    expect_exact_ordinate_right(prior_density_ordinate(law$density, above), law$limits[2L], paste(name, above))
    end <- prior_density_ordinate(law$density, law$end)
    expect_true(end$exact, label = name)
    expect_exact_ordinate_right(end, law$limits[3L], paste(name, law$end))
    expect_exact_ordinate_right(prior_density_ordinate(law$density, adjacent_doubles(law$end)[2L]), 0, name)
  }
  for(hypothesis in c("x = 0.99999999999999989", "x = 1", "x = 1.0000000000000002")){
    expect_error(hypothesis_BF(squared, hypothesis = hypothesis, parameter = "x"), class = "BayesTools_inexact_ordinate")
  }
  point <- hypothesis_BF(squared, hypothesis = "x = 4", parameter = "x", include_densities = TRUE)
  expect_lt(abs(point$prior_density / .0625 - 1), 1e-10)

  # two pieces whose jumps cancel: the point multipliers 1 (0.4) and 0.5 (0.2)
  # give the density 0.4 on [0.5, 2] (the variance 0.2 at 1); the doubles
  # next to 1 counted the piece that ends there (0.8 and 0.4). Each piece of
  # the variance lies on a known side of its end 1 (the exact image of the
  # bound), and the square root of each neighbour rounds onto 1: the piece's
  # limit there, 0.2, is its density to the tolerance (6f3a3cec refused the
  # neighbours as of an open side; development served 0.4)
  cancelling <- list(.prior_allocation_point(0, .4), .prior_allocation_point(1, .4), .prior_allocation_point(.5, .2))
  for(square in c(FALSE, TRUE)){
    density <- .prior_allocation_product_density(scale, cancelling, square = square)
    for(x in c(adjacent_doubles(1)[1L], 1, adjacent_doubles(1)[2L])){
      ordinate <- prior_density_ordinate(density, x)
      expect_true(ordinate$exact, label = paste(square, x))
      expect_exact_ordinate_right(ordinate, if(square) .2 else .4, paste(square, x))
    }
  }
})

test_that("the catalog laws of two gates are classified at the images of the scale prior's bounds", {

  # Two gated terms with Dirichlet(1, 1) weights and a U(1, 2) scale T. Under
  # "redistribute" the selected SD is 0 (both gates of the term closed: 0.5),
  # T (only its gate open: 0.25) and T sqrt(S) (both open: 0.25), so the
  # density has the limits 0.25 below and 0.5 above 1 (a jump: refused) and
  # 0.25 from inside at the end 2; under "remove" it is 0.5 T sqrt(S),
  # continuous at 1 with 0.5 there. The variance has half of these at 1 and
  # 1/4 at 4. Before, the redistributed law was exact 0.5 at 1.
  data <- data.frame(study = factor(c("a", "a", "b", "b")), esid = factor(1:4))
  law_of <- function(action, name){
    scale <- prior("uniform", list(1, 2))
    allocation <- random_variance_allocation(
      name = "split", terms = c(study = "study", esid = "esid"), sd = scale,
      weights = prior("dirichlet", list(alpha = c(1, 1))),
      inclusion = list(study = prior("spike", list(.5)), esid = prior("spike", list(.5))), gate_action = action)
    formula <- JAGS_formula(~ 1 + random(1 | study, name = "study", covariance = "diag") +
                              random(1 | esid, name = "esid", covariance = "diag"),
                            parameter = "mu", data = data, prior_list = list(intercept = prior("normal", list(0, 1))),
                            prior_random = prior_random(allocation = list(allocation)))
    design <- formula$formula_design
    split <- design$random_allocations$split
    gate_names <- .bt_random_effect_summary_allocation_gate_names(split)
    set.seed(1)
    n <- 400L
    weight <- stats::runif(n)
    samples <- cbind(0, weight, 1 - weight, matrix(stats::rbinom(n * length(gate_names), 1, .5), nrow = n),
                     stats::runif(n, 1, 2))
    colnames(samples) <- c("mu_intercept", paste0(split$weight_name, "[", 1:2, "]"), gate_names, split$source$name)
    fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), formula$prior_list,
                                       formula_design = list(mu = design))
    selected <- parameter_catalog_resolve(parameter_catalog(fit), name, "mu")
    list(density = parameter_prior_density(fit, selected),
         draws = as.numeric(parameter_draws(fit, selected)[[1L]][, 1L]))
  }
  point_hypothesis <- function(law, value, upper){
    draws <- structure(law$draws, class = c("marginal_posterior.simple", "marginal_posterior"))
    posterior_metadata(draws, "prior_density") <- law$density
    posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
    posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, upper))
    hypothesis_BF(draws, hypothesis = paste("x =", value), parameter = "x", include_densities = TRUE)
  }
  for(square in c(FALSE, TRUE)){
    name <- if(square) "study: var(intercept)" else "study: sd(intercept)"
    end <- if(square) 4 else 2
    factor <- if(square) .5 else 1
    redistributed <- law_of("redistribute", name)
    ordinate <- prior_density_ordinate(redistributed$density, 1)
    expect_false(ordinate$exact, label = name)
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_condition")
    expect_match(reason_of(ordinate), paste0("jumps at the requested value.*the limit ", .25 * factor,
                                         " below and the limit ", .5 * factor, " above"), label = name)
    expect_error(point_hypothesis(redistributed, 1, end), class = "BayesTools_inexact_ordinate")
    inward <- point_hypothesis(redistributed, end, end)
    expect_lt(abs(inward$prior_density / (.25 / if(square) 4 else 1) - 1), 1e-10, label = name)
    removed <- law_of("remove", name)
    common <- point_hypothesis(removed, 1, end)
    expect_lt(abs(common$prior_density / (.5 * factor) - 1), 1e-10, label = name)
  }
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

test_that("plotted densities finite at their displayed bounds keep the plot data of 48862e58", {

  # The singular edge is decided on the displayed density at the bounds of
  # the complete law: a square root of Beta(0.5, 1), uniform on the displayed
  # scale, gets no values although the source density is infinite at 0, and
  # the non-allocation priors of the plot path keep their plot data bit for
  # bit (hashes of the values recorded on 48862e58, on Windows).
  lin <- function(p) .prior_linear_combination_density(list(x = p), c(x = 1))
  plot_data <- function(density, ...) .prior_linear_density_to_plot_data(density, ...)
  sqrt_display <- list(transformation = "exp_lin", transformation_arguments = list(a = 0, b = .5),
                       transformation_settings = TRUE)
  beta_h1 <- lin(prior("beta", list(.5, 1)))
  halfnormal <- lin(prior("normal", list(0, 1), list(0, Inf)))
  gamma <- lin(prior("gamma", list(2, 2)))
  route <- .prior_density_route_from_adaptive(attr(beta_h1, "adaptive_evaluation", exact = TRUE))
  raw <- seq(1e-8, 1, length.out = 64L)^2
  expect_gt(length(.prior_linear_density_singular_edge_values(route, beta_h1, TRUE, raw)), 0L)
  expect_identical(.prior_linear_density_singular_edge_values(route, beta_h1, TRUE, raw, "exp_lin",
                                                              list(a = 0, b = .5)), numeric())
  cases <- list(
    sqrt_beta         = list(function() do.call(plot_data, c(list(beta_h1, n_points = 64L, x_range = c(1e-4, 1)),
                                                             sqrt_display)), "5f249bf1"),
    sqrt_gamma        = list(function() do.call(plot_data, c(list(gamma, n_points = 64L, x_range = c(0, 2)),
                                                             sqrt_display)), "6549273c"),
    exp_gamma         = list(function() plot_data(gamma, transformation = "exp", transformation_settings = TRUE),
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
      "5d9084e7"),
    allocation_u12    = list(function() plot_data(.prior_allocation_product_density(
      prior("uniform", list(1, 2)), list(.prior_allocation_share(1, 1, 1, 1)))), "7eee4688")
  )
  windows <- identical(.Platform$OS.type, "windows")
  for(name in names(cases)){
    data <- cases[[name]][[1L]]()
    expect_true(length(data$density$x) > 1L, info = name)
    if(windows){
      values <- unlist(lapply(data, function(part){
        c(part$x, part$y, attr(part, "x_range"), attr(part, "y_range"))
      }))
      expect_identical(.prior_density_ordinate_numeric_hash(values), cases[[name]][[2L]], info = name)
    }
  }
})

test_that("plotted values next to an infinite density are added only at bounds of the complete law", {

  # Point scales 0.6 and 1 times a Beta(1, 0.3) share (k = 3) have poles at
  # 0.6 sqrt(3), inside the support of the second component, and at sqrt(3),
  # the end of the support: only the end gets values (1.71677 and 1.72186 in
  # the default plot, which 48862e58 did not draw). The finite-ended U(1, 2)
  # times sqrt(U(0, 1)) gets none; its plot on [0, 2] with 64 points has 63
  # values instead of the 61 of 48862e58, each the closed form x on (0, 1] and
  # 2 - x on [1, 2): the density at the corner 2, unavailable there, is now
  # its limit 0, so the value 1e-6 inside the bound is no longer added and the
  # equally spaced grid takes values up to 2, and the vertex of the parabola
  # through the peak, 1 - 2^-53 next to the exact corner 1, is served from its
  # side (ddc59a00 refused it and left it out with a warning; 48862e58 warned
  # of the end 2 instead).
  mixture <- .prior_allocation_product_density(
    prior_mixture(list(prior("point", list(.6)), prior("point", list(1)))),
    list(.prior_allocation_share(1, .3, 3, .8), .prior_allocation_point(2, .2))
  )
  route <- .prior_density_route_from_adaptive(attr(mixture, "adaptive_evaluation", exact = TRUE))
  raw <- seq(0, 1.8, length.out = 200L)
  spacing <- raw[2L] - raw[1L]
  values <- .prior_linear_density_singular_edge_values(route, mixture, TRUE, raw)
  expect_gt(length(values), 0L)
  expect_true(all(values < sqrt(3) & values > sqrt(3) - 2 * spacing))
  pieces <- .prior_density_route_support_intervals(route)
  expect_true(any(pieces[, 1L] <= .6 * sqrt(3) & pieces[, 2L] > .6 * sqrt(3)))

  uniform <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(.prior_allocation_share(1, 1, 1, 1)))
  uniform_route <- .prior_density_route_from_adaptive(attr(uniform, "adaptive_evaluation", exact = TRUE))
  expect_identical(.prior_linear_density_singular_edge_values(uniform_route, uniform, TRUE,
                                                              seq(0, 2, length.out = 64L)), numeric())
  expect_identical(.prior_density_route_density(uniform_route, 2), 0)
  windows <- identical(.Platform$OS.type, "windows")
  hash <- function(data) .prior_density_ordinate_numeric_hash(unlist(lapply(data, function(part){
    c(part$x, part$y, attr(part, "x_range"), attr(part, "y_range"))
  })))
  if(windows){
    expect_identical(hash(.prior_linear_density_to_plot_data(mixture)), "18ae9316")
  }
  uniform_plot <- expect_no_warning(.prior_linear_density_to_plot_data(uniform, n_points = 64, x_range = c(0, 2)))
  curve <- uniform_plot$density
  expect_lt(max(abs(curve$y - pmax(0, pmin(curve$x, 2 - curve$x)))), 4 * .Machine$double.eps)
  # on every platform the curve keeps a value at its peak 1 (within 1e-12,
  # with a height within 1e-10 of 1; the last digits next to the peak differ
  # between platforms): without it every row stays on the closed form, but
  # the drawn peak falls to 0.9836 (the reviewer's check of 4b9c7b2a)
  peak <- abs(curve$x - 1) <= 1e-12
  expect_true(any(peak))
  if(any(peak)){
    expect_lt(max(abs(curve$y[peak] - 1)), 1e-10)
  }
  if(windows){
    # the vertex follows from the last digits of the heights next to the peak,
    # which are rounded differently on macOS arm64
    expect_identical(curve$y[curve$x == 1 - 2^-53], 1 - 2^-53)
    expect_length(curve$x, 63L)
    expect_identical(hash(uniform_plot), "29a5c39a")
  }
})

test_that("a lattice law infinite at its upper end stays inside its support and holds the probability there", {

  # A point scale 1 times three Beta(2, 0.2) shares (k = 1) has the density
  # ~ (1 - x)^(-0.4) below its end 1, for the SD and the variance: the grid
  # declares the end, stays below it (48862e58 had a height at 1.0004855 and
  # 1.0009713), and the area of the plotted curve over its last two spacings
  # holds the probability there (Monte Carlo draws of the shares). A uniform
  # scale on [0.5, 1] times the same shares ends at 1 with a finite density
  # (G = 1.6) and declares nothing, but stays inside its support as well.
  share <- .prior_allocation_share
  lattice <- function(source, square){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = source, law = list(zero = 0, terms = list(list(weight = 1, shares = rep(list(share(2, .2, 1, 1)), 3L)))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = square, what = "test")
  }
  set.seed(2)
  n <- 2e6
  draws <- sqrt(stats::rbeta(n, 2, .2) * stats::rbeta(n, 2, .2) * stats::rbeta(n, 2, .2))
  for(square in c(FALSE, TRUE)){
    label <- if(square) "variance" else "SD"
    density <- lattice(prior("point", list(1)), square)
    expect_identical(attr(density, "singular_bounds", exact = TRUE), list(lower = numeric(), upper = 1), label = label)
    expect_true(all(density$density$x < 1), label = label)
    expect_length(density$density$certified, length(density$density$x))
    curve <- .prior_linear_density_to_plot_data(density)$density
    x <- curve$x
    y <- curve$y
    expect_true(all(x < 1), label = label)
    n_x <- length(x)
    k <- min(which(x >= x[n_x] - 2 * stats::median(diff(x))))
    area <- sum(((y[-1L] + y[-n_x]) / 2 * diff(x))[k:(n_x - 1L)])
    probability <- mean(draws^(if(square) 2 else 1) > x[k] & draws^(if(square) 2 else 1) < x[n_x])
    expect_lt(abs(area / probability - 1), .05, label = label)

    bounded <- lattice(prior("uniform", list(.5, 1)), square)
    expect_null(attr(bounded, "singular_bounds", exact = TRUE), label = label)
    expect_true(all(bounded$density$x <= 1), label = label)
  }
})

# Draws on a support with a law as their prior density, for
# posterior_transform() and hypothesis_BF(), and the law of a transformation.
law_draws <- function(density, support){
  draws <- structure(seq(support[1L] + .01, support[2L] - .01, length.out = 257L),
                     class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- density
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(support)
  draws
}
transformed_law <- function(density, support, transformation, arguments){
  posterior_metadata(posterior_transform(law_draws(density, support), transformation, arguments), "prior_density")
}
expect_exact_value <- function(density, x, reference, label = x){
  ordinate <- prior_density_ordinate(density, x)
  expect_true(ordinate$exact, label = paste("exact at", label))
  expect_exact_ordinate_right(ordinate, reference, label)
}

test_that("an exact zero needs the outer end of the support of the complete law", {

  # Equal weights on T ~ U(1, 2) and T ~ U(1, 2 + 2^-49) times the point
  # multiplier 1, doubled by posterior_transform(): the first component ends
  # at 4 and the second at 4 + 2^-48, so the doubles in (4, 4 + 2^-48] have
  # the density 1 / (4 (1 + 2^-49)) of the second alone, those below 4 add 1/4
  # (closed forms), 4 is a jump, and only values beyond 4 + 2^-48 are outside.
  # ddc59a00 certified an exact zero at 4 + 2^-50 from the end 4 of the first
  # component, and hypothesis_BF() raised a zero ordinate.
  upper <- 2 + 2^-49
  law <- .prior_allocation_product_density(
    prior_mixture(list(prior("uniform", list(1, 2)), prior("uniform", list(1, upper)))),
    list(.prior_allocation_point(1, 1)), n_grid = 64L)
  doubled <- transformed_law(law, c(1, upper), "lin", list(a = 0, b = 2))
  second <- 1 / (4 * (upper - 1))
  expect_exact_value(doubled, 4 + 2^-50, second)
  expect_exact_value(doubled, 4 + 2^-48, second)
  expect_exact_value(doubled, 4 - 2^-51, .25 + second)
  expect_exact_value(doubled, 4 + 2^-48 + 2^-50, 0)
  expect_false(prior_density_ordinate(doubled, 4)$exact)
  draws <- posterior_transform(law_draws(law, c(1, upper)), "lin", list(a = 0, b = 2))
  point <- hypothesis_BF(draws, hypothesis = "x = 4.0000000000000009", parameter = "x", include_densities = TRUE)
  expect_lt(abs(point$prior_density / second - 1), 1e-10)
})

test_that("the sides of a corner are those the support intervals of the complete law reach", {

  # T ~ U(1, 2) with equal weights on T / 4 and T: the support is [0.25, 0.5]
  # with density 2 and [1, 2] with density 0.5. The ends next to the gap get
  # their inward limits and the gap is outside, as on 48862e58; ddc59a00
  # refused 0.5 and 1 as jumps inside the support.
  gap <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                           list(.prior_allocation_point(.25, .5), .prior_allocation_point(1, .5)),
                                           n_grid = 64L)
  for(case in list(c(.25, 2), c(.5, 2), c(.5 + 2^-53, 0), c(.75, 0), c(1 - 2^-53, 0), c(1, .5), c(2, .5))){
    expect_exact_value(gap, case[1L], case[2L])
  }
})

test_that("one-sided limits at a corner agree only within the tolerance of exact ordinates", {

  # T ~ U(1, 2), weight w on the point multiplier 1 and 1 - w on sqrt(S),
  # S ~ U(0, 1): T sqrt(S) is continuous at 1 with density 1 (x on (0, 1],
  # 2 - x on [1, 2)), so the limits at 1 are 1 - w below and 1 above. With
  # w = 2e-5 the jump is within the tolerance 1e-4 with the limits' error
  # estimates: the ordinate is exact, the mean 1 - w / 2 of the limits, within
  # 1e-4 of both (ddc59a00 returned the right limit 1, and the left one under
  # the decreasing map); with w = 1e-3 it is refused with a numerical condition
  # that names the jump and both limits. The same under the increasing map
  # 2 x and the decreasing map 3 - x (limits halved; sides swapped).
  for(w in c(2e-5, 1e-3)){
    law <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                             list(.prior_allocation_point(1, w), .prior_allocation_share(1, 1, 1, 1 - w)),
                                             n_grid = 64L)
    cases <- list(
      list(density = law, x = 1, limits = c(1 - w, 1)),
      list(density = transformed_law(law, c(0, 2), "lin", list(a = 0, b = 2)), x = 2, limits = c(1 - w, 1) / 2),
      list(density = transformed_law(law, c(0, 2), "lin", list(a = 3, b = -1)), x = 2, limits = c(1, 1 - w))
    )
    for(case in cases){
      label <- paste(w, case$x, case$limits[1L])
      ordinate <- prior_density_ordinate(case$density, case$x)
      if(w < 1e-4){
        expect_true(ordinate$exact, label = label)
        height <- exp(ordinate$log_density)
        expect_lt(abs(height / mean(case$limits) - 1), 1e-10, label = label)
        expect_lt(max(abs(height / case$limits - 1)), 1e-4, label = label)
      }else{
        expect_false(ordinate$exact, label = label)
        expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_condition")
        expect_match(reason_of(ordinate), paste0(
          "jumps at the requested value.*the limit ", format(signif(case$limits[1L], 6L)),
          " below and the limit ", format(signif(case$limits[2L], 6L)), " above"), label = label)
      }
    }
  }
})

test_that("images of truncation bounds are certified by error-free arithmetic in the units of the quantity", {

  # T ~ U(q, 2 q) times sqrt(k S), S ~ U(0, 1), squared: V = q^2 k U^2 S with
  # U ~ U(1, 2), whose density is 0.5 / c below c = q^2 k and
  # (sqrt(c / y) - 0.5) / c up to 4 c (closed form). With q = 2^600, k = 2^-600
  # and q = 2^-550, k = 2^500 the images c and 4 c are doubles although q^2 k
  # overflows or underflows on the way; ddc59a00 refused the interior 2 c and
  # made the corners infinite or zero.
  for(exponents in list(c(600, -600), c(-550, 500))){
    q <- 2^exponents[1L]
    k <- 2^exponents[2L]
    corner <- 2^(2 * exponents[1L] + exponents[2L])
    variance <- .prior_allocation_product_density(prior("uniform", list(q, 2 * q)), list(.prior_allocation_share(1, 1, k, 1)),
                                                  n_grid = 64L, square = TRUE)
    reference <- function(y) if(y <= corner) .5 / corner else if(y >= 4 * corner) 0 else (sqrt(corner / y) - .5) / corner
    for(y in corner * c(.5, 1, 2, 4, 4 + 2^-49)){
      expect_exact_value(variance, y, reference(y), paste(exponents[1L], y / corner))
    }
  }

  # Weights 1/3 and 2/3 on T / 2 and T, T ~ U(q, 2 q): the density is
  # 2 / (3 q) on [q / 2, 2 q] (the jumps at q cancel). Scales q = 2^995 and
  # 2^-940 keep their ends and the corner q (ddc59a00 refused them). For
  # q = 1, the cube and the reciprocal of the end 2 are the doubles 8 and 0.5
  # with the inward limits 1/18 and 8/3; the square root sqrt(2) of the end is
  # certified not to be a double, and exp(2) could not be certified: their
  # doubles are refused with reasons that say so.
  cancelling <- function(q) .prior_allocation_product_density(
    prior("uniform", list(q, 2 * q)), list(.prior_allocation_point(.5, 1 / 3), .prior_allocation_point(1, 2 / 3)), n_grid = 64L)
  for(q in c(2^995, 2^-940)){
    law <- cancelling(q)
    for(x in c(q / 2, q, 2 * q)) expect_exact_value(law, x, 2 / (3 * q), paste(log2(q), x / q))
  }
  law <- cancelling(1)
  expect_exact_value(transformed_law(law, c(.5, 2), "exp_lin", list(a = 0, b = 3)), 8, 1 / 18)
  expect_exact_value(transformed_law(law, c(.5, 2), "exp_lin", list(a = 0, b = -1)), .5, 8 / 3)
  root <- prior_density_ordinate(transformed_law(law, c(.5, 2), "exp_lin", list(a = 0, b = .5)), sqrt(2))
  expect_false(root$exact)
  expect_match(root$reason, "certified not to be a double", fixed = TRUE)
  exponential <- prior_density_ordinate(transformed_law(law, c(.5, 2), "exp", NULL), exp(2))
  expect_false(exponential$exact)
  expect_match(exponential$reason, "could not be certified", fixed = TRUE)

  # the arithmetic's three outcomes: a quotient of doubles that is no double
  # (1 / 3) is certified not to be one, but its product with 3 is the double 1,
  # so a further operation on it is not certified; a product of an inexact
  # dyadic number ((1 + 2^-27)^2) with a double stays certified inexact
  number <- .prior_exact_number
  third <- .prior_exact_divide(number(1), number(3))
  expect_identical(.prior_exact_double(third)$status, "inexact")
  expect_identical(.prior_exact_double(.prior_exact_multiply(third, number(3)))$status, "uncertified")
  expect_identical(.prior_exact_double(.prior_exact_add(number(2 / 3), third))$status, "uncertified")
  wide <- .prior_exact_multiply(number(1 + 2^-27), number(1 + 2^-27))
  expect_identical(.prior_exact_double(wide)$status, "inexact")
  expect_identical(.prior_exact_double(.prior_exact_multiply(wide, number(3)))$status, "inexact")
  expect_identical(.prior_exact_double(.prior_exact_multiply(number(3), number(.5)))[c("value", "status")],
                   list(value = 1.5, status = "exact"))
})

test_that("the neighbours of a certified exact image are served from their side", {

  # U(1, 2) times sqrt(U(0, 1)) has the density x on (0, 1] and 2 - x on
  # [1, 2): the doubles next to the exact image 1 of the lower bound are
  # ordinary values on a known side (ddc59a00 refused them), so its plot
  # keeps the vertex 1 - 2^-53 that 48862e58 drew. Its variance, 0.5 below 1
  # and 1 / sqrt(v) - 1 / 2 above, is continuous at the image 1 as well, but
  # its neighbours are reached through the rounded square root, whose
  # interval lies within D_min of the corner 1 of the numerical leaf: they
  # are refused (as by ddc59a00 and development; e7bc232b served them from
  # three values of the density). The square of a law that jumps at 1 (the
  # multipliers 0, 1 and sqrt(S) with 0.5, 0.25 and 0.25) keeps the refusal
  # next to 1, where the rounded square root lands on the jump and leaves its
  # side open.
  scale <- prior("uniform", list(1, 2))
  sd_law <- .prior_allocation_product_density(scale, list(.prior_allocation_share(1, 1, 1, 1)))
  for(x in c(1 - 2^-52, 1 - 2^-53, 1, 1 + 2^-52)) expect_exact_value(sd_law, x, min(x, 2 - x))
  variance <- .prior_allocation_product_density(scale, list(.prior_allocation_share(1, 1, 1, 1)), square = TRUE)
  expect_exact_value(variance, 1, .5)
  for(x in c(1 - 2^-53, 1 + 2^-52)){
    neighbour <- prior_density_ordinate(variance, x)
    expect_false(neighbour$exact, label = x)
    expect_s3_class(neighbour$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  jump_law <- .prior_allocation_product_density(scale, list(
    .prior_allocation_point(0, .5), .prior_allocation_point(1, .25), .prior_allocation_share(1, 1, 1, .25)))
  squared <- transformed_law(jump_law, c(0, 2), "exp_lin", list(a = 0, b = 2))
  for(x in c(1 - 2^-53, 1 + 2^-52)){
    neighbour <- prior_density_ordinate(squared, x)
    expect_false(neighbour$exact, label = x)
    expect_match(neighbour$reason, "reaches the source only after rounding", fixed = TRUE, label = x)
  }
  vertex <- hypothesis_BF(law_draws(sd_law, c(0, 2)), hypothesis = "x = 0.99999999999999989", parameter = "x",
                          include_densities = TRUE)
  expect_lt(abs(vertex$prior_density / (1 - 2^-53) - 1), 1e-10)
})

test_that("stored and plotted heights at corners are the ordinates there", {

  # Weights 1/3 and 2/3 on T / 2 and T, T ~ U(1, 2): the density is 2/3 on
  # [0.5, 2], continuous at 1 where two jumps cancel; ddc59a00 stored and
  # plotted 4/3 there (the sum of both leaves' inclusive end densities).
  law <- .prior_allocation_product_density(prior("uniform", list(1, 2)),
                                           list(.prior_allocation_point(.5, 1 / 3), .prior_allocation_point(1, 2 / 3)),
                                           n_grid = 25L, tail_prob = 2^-12)
  grid <- law$density
  knot <- which(grid$x == 1)
  expect_length(knot, 1L)
  expect_true(grid$certified[knot])
  expect_lt(abs(grid$y[knot] * grid$mass / (2 / 3) - 1), 1e-12)
  curve <- .prior_linear_density_to_plot_data(law, n_points = 25, x_range = c(.5, 2))$density
  expect_true(any(curve$x == 1))
  expect_lt(max(abs(curve$y[curve$x > .5 & curve$x < 2] - 2 / 3)), 1e-12)

  # weights 0.3 at zero, 0.2 on T and 0.5 on T sqrt(B), B ~ Beta(2, 2): the
  # density 0.5 g(x) + 0.2 on (1, 2), with
  # g(x) = int_max(1, x)^2 12 (x / t)^3 (1 - (x / t)^2) / t dt (closed form),
  # jumps at 1 (limits 0.5875 and 0.7875): the plot draws the display value,
  # their mean, not the right limit of ddc59a00, and every other row is the
  # closed form (the end 2 at its inward limit 0.2, then the drop to zero).
  g <- function(x){
    lo <- pmax(1, x)
    ifelse(x <= 0 | x >= 2, 0, 4 * x^3 * (lo^-3 - 2^-3) - 12 / 5 * x^5 * (lo^-5 - 2^-5))
  }
  gate <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(
    .prior_allocation_point(0, .3), .prior_allocation_point(1, .2), .prior_allocation_share(2, 2, 1, .5)))
  jump <- prior_density_ordinate(gate, 1)
  expect_false(jump$exact)
  expect_lt(abs(jump$provenance$display_value / (.5 * g(1) + .1) - 1), 1e-12)
  curve <- .prior_linear_density_to_plot_data(gate, n_points = 71, x_range = c(0, 2))$density
  n <- length(curve$x)
  expect_identical(c(curve$x[n - 1L], curve$x[n], curve$y[n]), c(2, 2, 0))
  reference <- .5 * g(curve$x) + .2 * (curve$x > 1 & curve$x < 2)
  reference[curve$x == 1] <- .5 * g(1) + .1
  reference[curve$x == 2] <- .2
  expect_true(any(curve$x == 1))
  expect_lt(max(abs(curve$y[-n] - reference[-n])), 1e-12)
})

test_that("a variance point hypothesis of a fit is classified at the written variance", {

  # A mean-variance allocation of three group SDs with T ~ U(1, 2) and the
  # Dirichlet(1, 0.5, 0.5) weights: the variance of group a is 3 T^2 S,
  # S ~ Beta(1, 1), whose density at 3 (the image of the bound 1 of T) is
  # 1/2 int_1^2 1 / (3 t^2) dt = 1/6 (closed form, inward from below and
  # continuous). ddc59a00 rechecked the prior at the rounded SD sqrt(3), which
  # is not an image it can certify, and refused the hypothesis.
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

test_that("a pole that coincides with a jump is refused with a classed condition naming both sides", {

  # Equal weights on the point scale 0.5 and T ~ U(1, 2), and on the
  # multipliers 1 and sqrt(4 S), S ~ Beta(2, 0.5): at 1, 0.5 sqrt(4 S) has a
  # pole from below, T starts (0.25 from above) and T sqrt(4 S) is continuous
  # with the density f(1) = int_1^2 f_S(1 / (4 t^2)) / (2 t^2) dt (integrate()),
  # so the right limit is 0.25 + 0.25 f(1). ddc59a00 refused it with a generic
  # rounding reason and no numerical condition.
  law <- .prior_allocation_product_density(
    prior_mixture(list(prior("point", list(.5)), prior("uniform", list(1, 2)))),
    list(.prior_allocation_point(1, .5), .prior_allocation_share(2, .5, 4, .5)), n_grid = 64L)
  right <- .25 + .25 * stats::integrate(function(t) stats::dbeta(1 / (4 * t^2), 2, .5) / (2 * t^2), 1, 2,
                                        rel.tol = 1e-12)$value
  ordinate <- prior_density_ordinate(law, 1)
  expect_false(ordinate$exact)
  expect_identical(ordinate$behavior, "unknown")
  expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_condition")
  expect_match(ordinate$reason, paste0("infinite (a pole) below and the limit ", format(signif(right, 6L)), " above"),
               fixed = TRUE)
  expect_exact_value(law, 1 + 2^-52, right)
})

test_that("lattice grids stay inside their support, reach their tail and hold their heights at finite ends", {

  # Three shares (a lattice law, display heights without certificates). The
  # SD of sqrt(42 S_1 S_2 S_3) (k = 2, 3, 7; shares Beta(2, 1/3)) ends at
  # sqrt(42), no double: the last knot is at most 6.4807406984078595, the
  # largest double whose exact square is at most 42 (exact rationals,
  # .work/tmp/alloc-edges/fix2/probes/clip-reference.py); ddc59a00 ended at
  # the next double, whose square exceeds 42.
  share <- .prior_allocation_share
  tail_prob <- .prior_linear_density_tail_prob()
  lattice <- function(shares, square, source = prior("point", list(1))){
    .bt_parameter_prior_density_multiplier_measure(
      source_prior = source, law = list(zero = 0, terms = list(list(weight = 1, shares = shares))),
      n_grid = 1024L, tail_prob = tail_prob, square = square, what = "test")
  }
  clipped <- lattice(list(share(2, 1 / 3, 2, 1), share(2, 1 / 3, 3, 1), share(2, 1 / 3, 7, 1)), FALSE)
  expect_lte(max(clipped$density$x), 6.4807406984078595)
  expect_lt(max(lattice(list(share(2, 1 / 3, 2, 1), share(2, 1 / 3, 3, 1), share(2, 1 / 3, 7, 1)), TRUE)$density$x), 42)

  # Three Beta(2, b) shares (k = 1) are singular at the end 1 for b = 0.2 and
  # 0.01: the probability above the last knot is at most tail_prob, bounded
  # above by prod P(S_i > y) (y the last knot's variance; the product exceeds
  # y only if every share does), or the last knot is the largest double below
  # 1. With b = 0.01 ddc59a00 left at least 84.9% above its last knot (the
  # reviewer's nested allocation).
  for(b in c(.2, .01)) for(square in c(FALSE, TRUE)){
    label <- paste(b, square)
    last <- max(lattice(rep(list(share(2, b, 1, 1)), 3L), square)$density$x)
    expect_lt(last, 1, label = label)
    above <- stats::pbeta(if(square) last else last^2, 2, b, lower.tail = FALSE)^3
    expect_true(last == 1 - 2^-53 || above <= tail_prob, label = paste(label, last, above))
  }

  # Heights next to the finite end 1 with G = sum(b) below, at and above 1,
  # within the display accuracy 1e-2 relative of the reviewer's independent
  # log-deficit convolution (mpmath, review2/probes-sol/lattice-reference.py,
  # at the reviewer's coordinates), read as plots read them (linear
  # interpolation of the stored values); ddc59a00 was 21% low at
  # 0.99908326744027409 for G = 1. No positive height at or beyond the end.
  cases <- list(
    below = list(a = c(2, 2, 2), b = c(.2, .2, .2), sd = c(0.99503322108455583, 11.229433429894, 0.99899852129561439, 21.511831378493),
                 variance = c(0.99503248936580557, 7.4674905152827, 0.9989983737551732, 14.214448870807)),
    equal = list(a = c(2, 2, 2), b = c(.25, .25, .5), sd = c(0.99541633720137068, 3.3758962821772, 0.99908326744027409, 3.4055116292779),
                 variance = c(0.99513131317044612, 1.7007520026806, 0.99902626263408922, 1.7053263736613)),
    above = list(a = c(2, 3, 5), b = c(.4, .6, .7), sd = c(0.99485519563937475, 0.60649482352823, 0.99931264274179044, 0.15184744842835),
                 variance = c(0.99475087561242881, 0.19260131013477, 0.99862575794358144, 0.075975946832673))
  )
  for(name in names(cases)) for(square in c(FALSE, TRUE)){
    case <- cases[[name]]
    grid <- lattice(Map(function(a, b) share(a, b, 1, 1), case$a, case$b), square)$density
    height <- grid$y * grid$mass
    expect_true(all(grid$x[height > 0] < 1), label = paste(name, square))
    points <- matrix(if(square) case$variance else case$sd, ncol = 2L, byrow = TRUE)
    for(i in seq_len(nrow(points))){
      read <- stats::approx(grid$x, height, xout = points[i, 1L])$y
      expect_lt(abs(read / points[i, 2L] - 1), 1e-2, label = paste(name, square, points[i, 1L]))
    }
  }
})

test_that("an image whose exact value lies below the normal range is not certified", {

  # The exact product 2^-1022 (1 - 2^-53) = 2^-1022 - 2^-1075 lies below the
  # smallest normal double and rounds up to it; 4b9c7b2a decided the range
  # after rounding and certified 0x1p-1022 for each of the eight sign and
  # operand orders (the reviewer's rational sweep,
  # .work/tmp/alloc-edges/review3/probes-sol/arithmetic.py). Publicly,
  # 2^-1022 U(0.125, 1 - 2^-53) reported the exact height 5.1e307 at 0x1p-1022,
  # outside its support (density zero); the value is now refused with the
  # classed bound-image condition.
  number <- .prior_exact_number
  for(a in c(1 - 2^-53, -(1 - 2^-53))) for(b in c(2^-1022, -2^-1022)) for(pair in list(c(a, b), c(b, a))){
    image <- .prior_exact_double(.prior_exact_multiply(number(pair[1L]), number(pair[2L])))
    expect_identical(image$status, "uncertified", label = sprintf("%a * %a", pair[1L], pair[2L]))
  }
  upper <- 1 - 2^-53
  law <- .prior_allocation_product_density(prior("uniform", list(.125, upper)), list(.prior_allocation_point(1, 1)),
                                           n_grid = 64L)
  scaled <- transformed_law(law, c(.125, upper), "lin", list(a = 0, b = 2^-1022))
  ordinate <- prior_density_ordinate(scaled, 2^-1022)
  expect_false(ordinate$exact)
  expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
})

test_that("an ordinate through a rounded inverse is exact only where the density is flat over its rounding", {

  # Y = sqrt(B) - 0.5, B ~ Beta(2, 0.2), has a pole at 0.5: the density
  # 2 b (b + 1) x^3 (1 - x^2)^(b - 1) of x = y + 0.5 (closed form, with
  # 1 - x = 0.5 - y exact here). The rounded inverse y + 0.5 maps two values
  # to one source value; 4b9c7b2a served the odd ones exact with errors of
  # about 20% (0x1.ffffffffffffdp-2: 9.19e11 against 1.16e12), which are now
  # refused with a classed condition, and the even ones, whose inverse is
  # exact, stay exact.
  beta <- .2
  law <- .prior_allocation_product_density(prior("point", list(1)), list(.prior_allocation_share(2, beta, 1, 1)),
                                           n_grid = 64L)
  shifted <- transformed_law(law, c(0, 1), "lin", list(a = -.5, b = 1))
  closed_form <- function(y){
    exp(log(2 * beta * (beta + 1)) + 3 * log1p(y - .5) + (beta - 1) * (log(.5 - y) + log(1.5 + y)))
  }
  for(y in c(0x1.ffffffffffffdp-2, 0x1.ffffffffffffbp-2, 0x1.ffffffffffff9p-2)){
    ordinate <- prior_density_ordinate(shifted, y)
    expect_false(ordinate$exact, label = sprintf("%a", y))
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  for(y in c(0x1.ffffffffffffep-2, 0x1.ffffffffffffcp-2, 0x1.ffffffffffffap-2, 0x1.ffffffffffff8p-2)){
    ordinate <- prior_density_ordinate(shifted, y)
    expect_true(ordinate$exact, label = sprintf("%a", y))
    expect_lt(abs(exp(ordinate$log_density) / closed_form(y) - 1), 1e-4, label = sprintf("%a", y))
  }
})

test_that("the limits at a continuous corner agree without overflow", {

  # Weights 1/3 and 2/3 on U(1, 1.125) and U(1.125, 1.375), scaled by
  # 2^-1022: the density (8/3) 2^1022 = 1.1984620899082105e308 on both sides
  # of the junction 1.125 2^-1022 (closed form); 4b9c7b2a added the two
  # limits before halving them and returned an exact infinite height.
  mixture <- prior_mixture(list(prior("uniform", list(1, 1.125), prior_weights = 1 / 3),
                                prior("uniform", list(1.125, 1.375), prior_weights = 2 / 3)))
  law <- .prior_allocation_product_density(mixture, list(.prior_allocation_point(1, 1)), n_grid = 64L)
  scaled <- transformed_law(law, c(1, 1.375), "lin", list(a = 0, b = 2^-1022))
  ordinate <- prior_density_ordinate(scaled, 1.125 * 2^-1022)
  expect_true(ordinate$exact)
  expect_identical(ordinate$behavior, "regular")
  expect_true(is.finite(ordinate$log_density))
  expect_lt(abs(exp(ordinate$log_density) / 1.1984620899082105e308 - 1), 1e-4)
})

test_that("stored zeros are certified only where the density is zero", {

  # Equal weights on sqrt(B) / 4 and sqrt(B), B ~ Beta(2000, 1): the
  # density is positive on (0, 1), but below about 0.83 it underflows (log
  # density -759.77 at 0.82539682539682535, where only the second component
  # reaches); 4b9c7b2a certified 50 such stored zeros (their exp(log density)
  # is zero as well). A stored zero is certified only at a structural zero.
  law <- .prior_allocation_product_density(prior("point", list(1)), list(
    .prior_allocation_share(2000, 1, .0625, .5), .prior_allocation_share(2000, 1, 1, .5)), n_grid = 64L)
  grid <- law$density
  zero <- which(grid$y == 0)
  positive <- vapply(grid$x[zero], function(x) is.finite(prior_density_ordinate(law, x)$log_density), logical(1))
  expect_gt(sum(positive), 40L)
  expect_false(any(grid$certified[zero][positive]))
})

test_that("variance hypotheses that share a rounded SD keep their own prior densities", {

  # A mean-variance allocation with a point scale 1 and Dirichlet(2, 0.1, 0.1)
  # weights: the variance of group a is V = 3 S, S ~ Beta(2, 0.2), with
  # f(v) = 0.24 (v / 3) (1 - v / 3)^(-0.8) / 3 (closed form). The written
  # variances 2.9999999999999991 and 2.9999999999999987 share one rounded SD;
  # 4b9c7b2a gave both rows of a joint call the prior density and Bayes
  # factor of the first statement, in either order.
  data <- data.frame(group = factor(rep(letters[1:3], 2)), study = factor(rep(c("s1", "s2"), each = 3)))
  formula <- JAGS_formula(~ 0 + group + random(0 + group | study, name = "study", covariance = "diag"),
                          parameter = "mu", data = data,
                          prior_list = list(group = prior_factor("normal", list(0, 1), contrast = "independent")),
                          prior_random = prior_random(
                            study = random_block(contrasts = c(group = "independent")),
                            allocation = random_variance_allocation(
                              name = "het", terms = "study", target = "sd_component", scale = "mean_variance",
                              sd = prior("point", list(1)), weights = prior("dirichlet", list(c(2, .1, .1))))))
  term <- formula$formula_design$random_effects[[1L]]
  allocation <- term$sd_binding$allocations[[1L]]
  set.seed(1024)
  n <- 400L
  gamma_draws <- matrix(stats::rgamma(n * 3, c(rep(2, n), rep(.1, 2 * n))), n, 3)
  shares <- gamma_draws / rowSums(gamma_draws)
  values <- cbind(matrix(0, n, 3), 1, shares, sqrt(3 * shares))
  colnames(values) <- c(paste0("mu_group[", 1:3, "]"), allocation$source_node,
                        paste0(allocation$weight_name, "[", 1:3, "]"), term$sd_parameter_names)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)), formula$prior_list,
                                     formula_design = list(mu = formula$formula_design))
  written <- c(2.9999999999999991, 2.9999999999999987)
  expect_identical(sqrt(written[1L]), sqrt(written[2L]))
  statements <- sprintf("(mu) var(group[a]) = %.17g", written)
  closed_form <- .24 * (written / 3) * ((3 - written) / 3)^(-.8) / 3
  separate <- lapply(statements, function(statement){
    hypothesis_BF(fit, statement, include_densities = TRUE, seed = 5)
  })
  for(order in list(1:2, 2:1)){
    joint <- hypothesis_BF(fit, statements[order], include_densities = TRUE, seed = 5)
    for(i in seq_along(order)){
      row <- order[i]
      expect_lt(abs(joint$prior_density[i] / closed_form[row] - 1), 1e-10, label = paste(order, collapse = ""))
      expect_equal(joint$prior_density[i], separate[[row]]$prior_density, tolerance = 1e-12)
      expect_equal(as.numeric(joint$BF[i]), as.numeric(separate[[row]]$BF), tolerance = 1e-12)
    }
  }
})

# A fit of nested allocations: 'levels' allocations that descend (outside
# groups o1, o2, ...) above a leaf allocation of the groups c (inside) and d,
# each with Dirichlet(alpha, beta) weights, so that the SD of c is the
# 'scale' times the square root of levels + 1 independent Beta(alpha, beta)
# shares.
nested_allocation_fit <- function(scale, alpha, beta, levels){
  outside <- paste0("o", seq_len(levels))
  groups <- c(outside, "c", "d")
  data <- as.data.frame(setNames(rep(list(factor(c("g1", "g1", "g2", "g2"))), length(groups)), groups))
  formula <- stats::as.formula(paste("~ 1 +", paste(sprintf('random(1 | %s, name = "%s", covariance = "diag")',
                                                            groups, groups), collapse = " + ")))
  weights <- prior("dirichlet", list(c(alpha, beta)))
  allocations <- list()
  for(i in seq_len(levels)){
    allocations[[i]] <- random_variance_allocation(
      name = paste0("level", i), terms = c(descend = paste0("group", i), outside = outside[i]),
      sd = if(i == 1L) scale, parent = if(i > 1L) allocation_ref(paste0("level", i - 1L), "descend"),
      weights = weights)
  }
  allocations[[levels + 1L]] <- random_variance_allocation(
    name = "leaf", terms = c(inside = "c", outside = "d"),
    parent = allocation_ref(paste0("level", levels), "descend"), weights = weights)
  result <- JAGS_formula(formula, parameter = "mu", data = data,
                         prior_list = list(intercept = prior("normal", list(0, 1))),
                         prior_random = prior_random(allocation = allocations))
  bound <- result$formula_design$random_allocations
  columns <- c("mu_intercept", unlist(lapply(bound, function(allocation) paste0(allocation$weight_name, "[", 1:2, "]"))))
  values <- matrix(rep(c(0, rep(c(.4, .6), length(bound))), each = 4L), nrow = 4L, dimnames = list(NULL, columns))
  .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(values)), result$prior_list,
                              formula_design = list(mu = result$formula_design))
}

test_that("lattice grids of a mixture of point scales whose pieces end apart are returned", {

  # Equal weights on the point scales 1 and 1.02 (and 1 and 1 + 2^-29) times
  # three Beta(2, 0.2) shares: the pieces end at 1 and 1.02, inside the
  # deficit window of each other; 4b9c7b2a failed with 'only 0's may be mixed
  # with negative subscripts'. Heights read as plots read them, against an
  # independent quadrature of the density of S_1 S_2 S_3
  # (.work/tmp/alloc-edges/fix3/references/r16-mixture-reference.py, which
  # agrees with itself at 60 and 120 nodes to 2e-15).
  references <- list(
    separated = list(scale = 1.02,
                     sd = rbind(c(.5, 0.31501042897846565), c(.9, 2.48825763400156), c(.98, 5.314890604440823),
                                c(1.01, 4.144916185186437)),
                     variance = rbind(c(.25, 0.31501042897846565), c(.81, 1.382365352223089),
                                      c(.96, 2.7021785387167894), c(1.02, 2.0477486917516865))),
    near = list(scale = 1 + 2^-29,
                sd = rbind(c(.5, 0.3271865769957096), c(.9, 2.653132213417988), c(.98, 6.201464797634357)),
                variance = rbind(c(.25, 0.3271865769957096), c(.81, 1.473962340787771), c(.96, 3.150267495849139)))
  )
  for(name in names(references)){
    reference <- references[[name]]
    fit <- nested_allocation_fit(prior_mixture(list(prior("point", list(1)), prior("point", list(reference$scale)))),
                                 2, .2, 2L)
    catalog <- parameter_catalog(fit)
    for(unit in c("sd", "variance")){
      query <- if(unit == "sd") "c: sd(intercept)" else "c: var(intercept)"
      grid <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, query, "mu"), n_grid = 1024)$density
      points <- reference[[unit]]
      read <- stats::approx(grid$x, grid$y * grid$mass, xout = points[, 1L])$y
      expect_lt(max(abs(read / points[, 2L] - 1)), 1e-2, label = paste(name, unit))
    }
  }
})

test_that("a large integer power of a quantity keeps its ordinary ordinates", {

  # X ~ U(1 - 2^-45, 1 + 2^-45) raised to 2^31: at 1 the density is
  # f_X(1) / 2^31 = 2^44 / 2^31 = 8192 (closed form). 4b9c7b2a coerced the
  # doubled exponent to an R integer and failed ('missing value where
  # TRUE/FALSE needed').
  support <- c(1 - 2^-45, 1 + 2^-45)
  law <- .prior_allocation_product_density(prior("uniform", as.list(support)), list(.prior_allocation_point(1, 1)),
                                           n_grid = 64L)
  draws <- structure(seq(support[1L], support[2L], length.out = 129L),
                     class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- law
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(support)
  power <- posterior_metadata(posterior_transform(draws, "exp_lin", list(a = 0, b = 2^31)), "prior_density")
  ordinate <- prior_density_ordinate(power, 1)
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / 8192 - 1), 1e-10)
})

test_that("lattice heights within the rounding error of their convolutions are left out", {

  # A point scale 1 times four Beta(10000, 1) shares: -2 log(SD) and
  # -log(variance) are Gamma(4, 10000) (closed form). 4b9c7b2a kept the SD
  # height 4.96e-13 at 0.9976145835725061 against the density 6.56e-13 (24%
  # low, below the FFT rounding of the lattice); every kept height is now
  # within the display accuracy 1e-2, and the grid still covers the mode.
  fit <- nested_allocation_fit(prior("point", list(1)), 10000, 1, 3L)
  catalog <- parameter_catalog(fit)
  for(power in c(2, 1)){
    query <- if(power == 2) "c: sd(intercept)" else "c: var(intercept)"
    law <- parameter_prior_density(fit, parameter_catalog_resolve(catalog, query, "mu"), n_grid = 1024)
    grid <- law$density
    truth <- power * stats::dgamma(-power * log(grid$x), 4, rate = 10000) / grid$x
    expect_lt(max(abs(grid$y * grid$mass / truth - 1)), 1e-2, label = query)
    mode <- exp(-3 / 10000 / power)
    expect_true(min(grid$x) < mode && mode < max(grid$x), label = query)
    expect_match(attr(law, "provenance_unavailable"), "are left out", fixed = TRUE)
  }
})

test_that("a lattice range ends at the largest double inside an irrational end and reports the tail above it", {

  # Three Beta(2, 0.01) shares with k = 2, 3, 7 end at the SD sqrt(42), no
  # double, and the variance 42. The last value is the largest double whose
  # exact square is below 42, 0x1.9ec474a261263p+2, and the double below 42
  # (exact rationals; 4b9c7b2a ended the SD 1610 doubles lower). Above them
  # lies about a third of the probability, far more than the tail: at least
  # P(S > y^(1/3))^3 and at most P(S > y)^3, y = x^2 / 42 or x / 42, with
  # P(S > c) = (1 - c)^b (1 + b c) (closed form,
  # .work/tmp/alloc-edges/fix3/references/r19-tail-reference.py, 50 digits),
  # which the reason and the provenance report.
  share <- .prior_allocation_share
  references <- list(
    sd = list(last = 0x1.9ec474a261263p+2, lower = 0.33839350761965321, upper = 0.34973223215152222),
    variance = list(last = 0x1.4ffffffffffffp+5, lower = 0.33535185355091403, upper = 0.34658865982244385)
  )
  for(unit in names(references)){
    reference <- references[[unit]]
    law <- .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior("point", list(1)),
      law = list(zero = 0, terms = list(list(weight = 1, shares = lapply(c(2, 3, 7), function(k) share(2, .01, k, 1))))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = unit == "variance", what = "test")
    last <- max(law$density$x)
    expect_identical(last, reference$last, label = sprintf("%s %a", unit, last))
    bounds <- attr(law, "upper_tail_probability")
    expect_false(is.null(bounds), label = paste(unit, "bounds missing"))
    if(!is.null(bounds)){
      expect_lt(abs(bounds[["lower"]] / reference$lower - 1), 1e-8, label = unit)
      expect_lt(abs(bounds[["upper"]] / reference$upper - 1), 1e-8, label = unit)
    }
    expect_match(attr(law, "provenance_unavailable"), "lies above the last value", fixed = TRUE)
    ordinate <- prior_density_ordinate(law, last)
    expect_identical(ordinate$provenance$upper_tail_probability, bounds)
    expect_match(ordinate$reason, "lies above the last value", fixed = TRUE)
  }
})

test_that("an empty display grid and a refusal next to an exact bound carry classed conditions", {

  # The variance of T sqrt(S), T, S ~ Beta(1, 0.2), has no display value with
  # a finite density at n_grid = 64; 4b9c7b2a failed in seq() ('from' must
  # be a finite number).
  expect_error(
    .prior_allocation_product_density(prior("beta", list(1, .2)), list(.prior_allocation_share(1, .2, 1, 1)),
                                      n_grid = 64L, square = TRUE),
    class = "BayesTools_numerical_unavailable"
  )
  # U(1, 2) sqrt(U(0, 1)) at 2 - 2^-52, next to the exact image 2: the
  # quadrature is rejected by its diagnostics (the closed-form height is
  # 2^-52), and the refusal now records the classed condition (4b9c7b2a
  # recorded none).
  law <- .prior_allocation_product_density(prior("uniform", list(1, 2)), list(.prior_allocation_share(1, 1, 1, 1)),
                                           n_grid = 64L)
  ordinate <- prior_density_ordinate(law, 2 - 2^-52)
  expect_false(ordinate$exact)
  expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
})

test_that("an ordinate through a rounded inverse is exact only where a bound over the inverse's interval shows it", {

  # Y = X - 1 of a mixture of U(1, 2) and, with weight w, N(1.5 + 2^-52,
  # 2^-54). At 0.5 + 2^-53 the exact inverse 1.5 + 2^-53 rounds to 1.5, two
  # SDs from the narrow component's mean: the density is
  # 1 - w + w phi(2) 2^54 (closed form; 1.0194522957336133 for w = 2e-17),
  # while at the computed inverse and at the ends of its rounding it is
  # 1.0000482. 5e07addf served that value as exact; a bound over the
  # interval of the inverse sees the component's mode inside it and refuses
  # the value with a classed condition. Values away from the narrow
  # component keep their exact ordinates 1 - w.
  for(w in c(1e-17, 2e-17)){
    mixture <- prior_mixture(list(prior("uniform", list(1, 2), prior_weights = 1 - w),
                                  prior("normal", list(1.5 + 2^-52, 2^-54), prior_weights = w)))
    law <- .prior_linear_combination_density(list(s = mixture), c(s = 1), n_grid = 64L)
    draws <- structure(seq(1.1, 1.9, length.out = 50L), class = c("marginal_posterior.simple", "marginal_posterior"))
    posterior_metadata(draws, "prior_density") <- law
    posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
    posterior_metadata(draws, "support") <- posterior_support_attribute(c(-Inf, Inf))
    shifted <- posterior_metadata(posterior_transform(draws, "lin", list(a = -1, b = 1)), "prior_density")
    ordinate <- prior_density_ordinate(shifted, .5 + 2^-53)
    expect_false(ordinate$exact, label = paste("narrow component", w))
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
    for(y in c(.25, .7)){
      expect_exact_value(shifted, y, 1 - w, label = paste(w, y))
    }
  }
})

test_that("the inverse of a power map is an exact integer power only where b n = 1 exactly", {

  # The double b = 1/3 lies below one third (3 b = 1 - 2^-54), so the inverse
  # of the power 1.5 is 1.5^(1 / b), 1.03 SDs of X ~ N(3.375, 2^-52)
  # truncated to positive values above 1.5^3 = 3.375: the density at 1.5 is
  # 7.162081728586534e15 (.work/tmp/alloc-edges/review4/probes-sol/references.py,
  # 95 digits), and 5e07addf served the exact 1.2127565061168036e16 of the
  # source at 3.375. The rounded inverse is now bounded and refused. The
  # square root of a power with b = 1/2 keeps its exact ordinates
  # (2 y dgamma(y^2, 3, 2), closed form).
  normal <- prior("normal", list(3.375, 2^-52), truncation = list(lower = 0, upper = Inf))
  law <- .prior_linear_combination_density(list(x = normal), c(x = 1), n_grid = 64L)
  draws <- structure(3.375 + seq(-4, 4, length.out = 50L) * 2^-52,
                     class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- law
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, Inf))
  power <- posterior_metadata(posterior_transform(draws, "exp_lin", list(a = 0, b = 1/3)), "prior_density")
  ordinate <- prior_density_ordinate(power, 1.5)
  expect_false(ordinate$exact)
  expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")

  gamma <- .prior_linear_combination_density(list(x = prior("gamma", list(3, 2))), c(x = 1), n_grid = 64L)
  root <- transformed_law(gamma, c(.1, 3), "exp_lin", list(a = 0, b = 1/2))
  for(y in c(.5, .9, 1.3)){
    expect_exact_value(root, y, 2 * y * stats::dgamma(y^2, 3, 2), label = y)
  }
})

test_that("a log-source ordinate whose rounded inverse reaches the pole of its density is refused", {

  # The log intercept of a formula with a Beta(2, 0.2) intercept truncated to
  # [0.25, 1]: Z = log(B) has the density e^(2 z) (1 - e^z)^(-0.8) / P(B > 0.25)
  # times 1 / B(2, 0.2), which is infinite at 0. At z = -2^-55 and
  # -3 2^-55 the rounded exp() reaches 1 and 1 - 2^-54, where 5e07addf served
  # Inf and 1.405e12 as exact; the true densities are 4.259214371294084e12
  # and 1.768611706925365e12 (.work/tmp/alloc-edges/review4/probes-sol/references.py).
  # Both are now refused with a classed condition; values away from 0 keep
  # their exact closed-form ordinates.
  formula <- ~ x
  attr(formula, "log(intercept)") <- TRUE
  compiled <- JAGS_formula(formula, parameter = "ls", data = data.frame(x = c(-1, 0, 1)),
                           prior_list = list(intercept = prior("beta", list(2, .2), truncation = list(lower = .25, upper = 1)),
                                             x = prior("normal", list(0, .5))))
  draws <- cbind(ls_intercept = seq(.35, .95, length.out = 100L), ls_x = seq(-.25, .25, length.out = 100L))
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                     formula_design = list(ls = compiled$formula_design))
  # the prior draws and the display range of the truncated Beta warn that
  # its quantiles next to the upper bound are unavailable; they are not
  # under test here
  quantile_warnings_muffled <- function(expr){
    withCallingHandlers(expr, warning = function(w){
      if(grepl("quantile is numerically unavailable", conditionMessage(w))) invokeRestart("muffleWarning")
    })
  }
  samples <- quantile_warnings_muffled(
    as_mixed_posteriors(fit, parameters = c("ls_intercept", "ls_x"), n_prior_samples = 1024L)
  )
  marginal <- quantile_warnings_muffled(marginal_posterior(samples, "ls_x", formula = ~ x, prior_samples = TRUE))
  law <- posterior_metadata(marginal[["0SD"]], "prior_density")
  for(z in c(-2^-55, -3 * 2^-55)){
    ordinate <- prior_density_ordinate(law, z)
    expect_false(ordinate$exact, label = sprintf("%a", z))
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  closed_form <- function(z){
    exp(log(.2 * 1.2) + 2 * z - .8 * log(-expm1(z)) - stats::pbeta(.25, 2, .2, lower.tail = FALSE, log.p = TRUE))
  }
  for(z in c(-.1, -.5, -1.2)){
    expect_exact_value(law, z, closed_form(z), label = z)
  }
})

test_that("lattice pieces whose ends round to one logarithm keep their own distances", {

  # Equal weights on the point scales 100 and its successor times three
  # Beta(2, 0.01) shares (k = 1): the pieces end at 100 and 100 + 2^-46 in
  # the SD, whose logarithms are one double. The last values are 100 and the
  # largest double below the variance end (100 + 2^-46)^2, and the
  # probability above them and their heights are, from the deficit kernels
  # of the shares (.work/tmp/alloc-edges/review4/probes-sol/references.py,
  # 'R19 100-sd' and '100-var'), 0.17592736688147 and 0.17061706924772,
  # 3.7139363621797e11 and 5.0025453742649e9. 5e07addf measured both pieces
  # from the end chosen by the rounded logarithm: it reported the tail
  # [0.3406120, 0.3520251] and twice the variance height. Reported tail
  # bounds enclose the probability, and heights meet the display accuracy
  # of 1e-2.
  share <- .prior_allocation_share
  successor <- 100 + 2^-46
  references <- list(
    sd = list(last = 100, tail = 0.17592736688147030, height = 371393636217.96660),
    variance = list(last = 0x1.3880000000001p+13, tail = 0.17061706924772067, height = 5002545374.2648486)
  )
  for(unit in names(references)){
    reference <- references[[unit]]
    law <- .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior_mixture(list(prior("point", list(100)), prior("point", list(successor)))),
      law = list(zero = 0, terms = list(list(weight = 1, shares = rep(list(share(2, .01, 1, 1)), 3L)))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = unit == "variance", what = "test")
    last <- max(law$density$x)
    expect_identical(last, reference$last, label = sprintf("%s %a", unit, last))
    bounds <- attr(law, "upper_tail_probability")
    expect_false(is.null(bounds), label = paste(unit, "bounds missing"))
    if(!is.null(bounds)){
      expect_lte(bounds[["lower"]], reference$tail, label = paste(unit, "lower"))
      expect_gte(bounds[["upper"]], reference$tail, label = paste(unit, "upper"))
    }
    height <- law$density$y[length(law$density$y)] * law$density$mass
    expect_lt(abs(height / reference$height - 1), 1e-2, label = paste(unit, "height"))
  }
})

test_that("a lattice range whose planned end rounds inward reports the tail above its last value", {

  # Equal weights on the point scales 1000 and its successor times three
  # Beta(2, 0.01) shares: about 35.9% of the probability lies above the last
  # values (0.35903467905081 for the SD and 0.35924769988280 for the
  # variance, .work/tmp/alloc-edges/review4/probes-sol/references.py,
  # 'R19 1000-sd' and '1000-var'), where 5e07addf reported no bounds because
  # the last value did not lie below the plan rounded to the support.
  share <- .prior_allocation_share
  successor <- 1000 + 2^-43
  references <- list(sd = 0.35903467905080937, variance = 0.35924769988280250)
  for(unit in names(references)){
    law <- .bt_parameter_prior_density_multiplier_measure(
      source_prior = prior_mixture(list(prior("point", list(1000)), prior("point", list(successor)))),
      law = list(zero = 0, terms = list(list(weight = 1, shares = rep(list(share(2, .01, 1, 1)), 3L)))),
      n_grid = 1024L, tail_prob = .prior_linear_density_tail_prob(), square = unit == "variance", what = "test")
    bounds <- attr(law, "upper_tail_probability")
    expect_false(is.null(bounds), label = paste(unit, "bounds missing"))
    if(!is.null(bounds)){
      expect_lte(bounds[["lower"]], references[[unit]], label = paste(unit, "lower"))
      expect_gte(bounds[["upper"]], references[[unit]], label = paste(unit, "upper"))
    }
    expect_match(attr(law, "provenance_unavailable"), "lies above the last value", fixed = TRUE)
  }
})

test_that("a lattice end of more than 16 factors reports the tail above its last value", {

  # Thirteen Beta(2, 0.001) shares with k = 2 end at the SD sqrt(8192); the
  # end has 17 factors, beyond the exact expansions, so the last value lies
  # below the largest double inside the end (0x1.6a09e667f3bcc p+6, 4276
  # doubles above it, .work/tmp/alloc-edges/review4/probes-sol/references.py,
  # 'R19 17 factors') and most of the probability lies above it. The
  # reported bounds enclose those of the closed-form share tails
  # P(S > c) = (1 - c)^b (1 + b c), c = y^(1/13) for the lower and y for the
  # upper bound, y = x^2 / 8192, widened by the rounding of the end (about
  # 1.5e-4 here).
  share <- .prior_allocation_share
  b <- .001
  law <- .bt_parameter_prior_density_multiplier_measure(
    source_prior = prior("point", list(1)),
    law = list(zero = 0, terms = list(list(weight = 1, shares = rep(list(share(2, b, 2, 1)), 13L)))),
    n_grid = 128L, tail_prob = .prior_linear_density_tail_prob(), square = FALSE, what = "test")
  last <- max(law$density$x)
  expect_lt(last, 0x1.6a09e667f3bccp+6)
  bounds <- attr(law, "upper_tail_probability")
  expect_false(is.null(bounds))
  # P(S > c) from the gap g = 1 - c, which is about 1e-12 here: 1 - y is
  # taken from 8192 - x^2 (within 1e-4 of it) and 1 - y^(1/13) through
  # expm1() and log1p(), so these values are within about 1e-6 (50-digit
  # values of .work/tmp/alloc-edges/fix4/references-r27.py
  # for the last value 0x1.6a09e667f2b18p+6: 0.68679384922856676 and
  # 0.71008062145576129)
  above <- function(g) g^b * (1 + b * (1 - g))
  gap <- (8192 - last * last) / 8192
  if(!is.null(bounds)){
    lower <- above(-expm1(log1p(-gap) / 13))^13
    upper <- above(gap)^13
    expect_true(bounds[["lower"]] <= lower * (1 + 1e-5) && bounds[["lower"]] >= lower * (1 - 1e-3),
                label = sprintf("lower %.17g against %.17g", bounds[["lower"]], lower))
    expect_true(bounds[["upper"]] >= upper * (1 - 1e-5) && bounds[["upper"]] <= upper * (1 + 1e-3),
                label = sprintf("upper %.17g against %.17g", bounds[["upper"]], upper))
  }
  expect_match(attr(law, "provenance_unavailable"), "lies above the last value", fixed = TRUE)
})

test_that("the one-sided limit applies at the exact image of a support end and not at its neighbours", {

  # Beta(2, 0.2) under the square root and then lin(-0.5): the pole at 1 has
  # the exact images sqrt(1) = 1 and 1 - 0.5 = 0.5, where the ordinate is the
  # infinite one-sided limit. The double 0.5 - 2^-53 two units below it has
  # the inverse 1 - 2^-53 inside the support, where the density is
  # 2 u dbeta(u^2, 2, 0.2) = 1.599886069719263e12 (closed form, u = 1 - 2^-53);
  # e7bc232b took that neighbour as the end and served Inf as exact. It is now
  # an ordinary value inside the support, refused with a classed condition
  # (its rounded square-root inverse reaches the pole) or right to the
  # tolerance. The double 0.5 - 2^-54 next to the end has an inverse that
  # rounds onto the pole and is refused; the double 0.5 + 2^-53 above it lies
  # outside the support (decided exactly), where the density is zero.
  beta <- .prior_linear_combination_density(list(b = prior("beta", list(2, .2))), c(b = 1), n_grid = 64L)
  root <- transformed_law(beta, c(0, 1), "exp_lin", list(a = 0, b = .5))
  shifted <- transformed_law(root, c(0, 1), "lin", list(a = -.5, b = 1))
  reference <- function(y){
    u <- y + .5
    2 * u * stats::dbeta(u^2, 2, .2)
  }
  inside <- .5 - 2^-53
  expect_identical(sprintf("%a", inside), "0x1.ffffffffffffep-2")
  ordinate <- prior_density_ordinate(shifted, inside)
  expect_false(identical(ordinate$behavior, "infinite"))
  expect_true(is.na(ordinate$log_density) || is.finite(ordinate$log_density))
  if(isTRUE(ordinate$exact)){
    expect_exact_ordinate_right(ordinate, reference(inside), "0.5 - 2^-53")
  }else{
    expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  neighbour <- prior_density_ordinate(shifted, .5 - 2^-54)
  expect_false(neighbour$exact)
  expect_s3_class(neighbour$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  end <- prior_density_ordinate(shifted, .5)
  expect_identical(end$behavior, "infinite")
  expect_true(end$exact)
  beyond <- prior_density_ordinate(shifted, .5 + 2^-53)
  expect_identical(beyond$behavior, "zero")
  expect_true(beyond$exact)
  expect_match(beyond$reason, "outside", fixed = TRUE)
  expect_exact_value(shifted, .375, reference(.375))

  # the allocation share Beta(2, 0.2) under lin(-0.5), whose numerical leaf
  # serves the doubles below its pole from their exact inverses (closed form
  # 2 b (b + 1) (1 + y - 1/2)^3 ((1/2 - y)(3/2 + y))^(b - 1)): unchanged
  b <- .2
  share <- .prior_allocation_product_density(prior("point", list(1)), list(.prior_allocation_share(2, b, 1, 1)),
                                             n_grid = 64L)
  allocated <- transformed_law(share, c(0, 1), "lin", list(a = -.5, b = 1))
  closed_form <- function(y) exp(log(2 * b * (b + 1)) + 3 * log1p(y - .5) + (b - 1) * (log(.5 - y) + log(1.5 + y)))
  for(y in c(.5 - 2^-53, .5 - 2^-52, .5 - 2^-51, .375)){
    expect_exact_value(allocated, y, closed_form(y), label = sprintf("%a", y))
  }
  for(y in c(.5 - 3 * 2^-54, .5 - 5 * 2^-54)){
    refused <- prior_density_ordinate(allocated, y)
    expect_false(refused$exact, label = sprintf("%a", y))
    expect_s3_class(refused$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  }
  expect_identical(prior_density_ordinate(allocated, .5)$behavior, "infinite")
})

test_that("the side of a value is established against both support ends", {

  # X ~ U(1, 1 + 2^-52), one double wide, under Y = X - 1 and Y = 1 - X: the
  # images of the ends are 0 and +-2^-52, both exact. A value next to one end
  # lies within the band of the other as well; 8cce5fd1 decided its side from
  # the first end alone and served the double one above the image of the upper
  # end, +-0x1.0000000000001p-52 (outside, truth 0), as the regular density
  # 2^52. Every near end now decides: outside one end is outside the support.
  # The image of an end takes the one-sided limit 2^52, and doubles strictly
  # between the images are inside.
  source <- prior("uniform", list(1, 1 + 2^-52))
  for(direction in c(1, -1)){
    arguments <- list(a = -direction, b = direction)
    law <- .prior_linear_combination_density(list(x = source), c(x = 1), n_grid = 64L,
                                             output_transformation = "lin",
                                             output_transformation_arguments = arguments)
    route <- list(type = "transform", source = list(type = "scalar", prior = source, offset = 0, scale = 1),
                  transformation = "lin", arguments = arguments)
    outside <- direction * (2^-52 + 2^-104)
    expect_identical(sprintf("%a", abs(outside)), "0x1.0000000000001p-52")
    for(y in direction * c(2^-52 + 2^-104, 2^-51)){
      for(ordinate in list(prior_density_ordinate(law, y), .prior_density_route_ordinate(route, y))){
        expect_identical(ordinate$behavior, "zero", label = sprintf("%a", y))
        expect_true(ordinate$exact, label = sprintf("%a", y))
        expect_identical(ordinate$log_density, -Inf)
      }
    }
    for(y in direction * c(2^-52, 2^-52 - 2^-105, 2^-104)){
      for(ordinate in list(prior_density_ordinate(law, y), .prior_density_route_ordinate(route, y))){
        expect_true(ordinate$exact, label = sprintf("%a", y))
        expect_equal(exp(ordinate$log_density), 2^52, tolerance = 1e-12, label = sprintf("%a", y))
      }
    }
  }
})

test_that("the hull of a mixture is taken from the enclosures of its components' ends", {

  # The model mixture of x in {U(0.5, 1 - 2^-53), 0} and z in {-1, U(-0.5, 2^-54)},
  # (1 + 2^-52) x + z, doubled: the row (U, -1) ends at
  # (1 + 2^-52)(1 - 2^-53) - 1 = 2^-53 - 2^-105, computed 0 (error 2.2e-16),
  # the row (0, U) at 2^-54 exactly. 8cce5fd1 took the larger computed end,
  # 2^-54, and served the double 2 (2^-54 + 2^-106) = 0x1.0000000000001p-53,
  # inside the first row, as an exact zero; the truth there is 0.5 (1 + 2^-104)
  # (mpmath at 60 digits: weight 1/2 of the
  # first row's density 1 / (1/2 - 2^-105), halved by the doubling). The ends' exact forms
  # now decide which component reaches farthest.
  context <- .prior_density_model_mixture_context(
    list(x = list(prior("uniform", list(.5, 1 - 2^-53)), prior("point", list(0))),
         z = list(prior("point", list(-1)), prior("uniform", list(-.5, 2^-54)))),
    c("x", "z"))
  law <- .prior_density_from_context(context, c(x = 1 + 2^-52, z = 1), output_transformation = "lin",
                                     output_transformation_arguments = list(a = 0, b = 2))
  y <- 2^-53 + 2^-105
  expect_identical(sprintf("%a", y), "0x1.0000000000001p-53")
  expect_exact_value(law, y, 0.5)
  # the image 2^-52 - 2^-104 of the hull's end is itself a double: the limit
  # there, zero one double beyond it
  expect_exact_value(law, 2^-52 - 2^-104, 0.5)
  expect_exact_value(law, 2^-52, 0)

  # where the enclosures overlap, the end is ambiguous: an end computed 0
  # within 2.2e-16 and an exact end 2^-54 leave the hull's end in
  # [2^-54, 2.2e-16], and no component's limit applies there
  parts <- list(
    .prior_density_route_end_list(c(-.5, 0), c(TRUE, FALSE), c(0, 2^-52)),
    .prior_density_route_end_list(c(-.5, 2^-54), c(TRUE, TRUE))
  )
  route <- list(type = "mixture", components = list(NULL, NULL), weights = c(.5, .5))
  end <- .prior_density_route_mixture_end(route, 1:2, parts, 2L)
  expect_true(end$ambiguous)
  expect_false(end$exact)
  expect_lte(end$value - end$error, 2^-54)
  expect_gte(end$value + end$error, 2^-52)
  images <- .prior_density_ordinate_end_images(c(-.5, end$value), c(TRUE, FALSE), "lin", list(a = 0, b = 1),
                                               c(0, end$error), source_ambiguous = c(FALSE, TRUE))
  for(value in c(2^-54, 2^-53, 2^-52)){
    expect_identical(.prior_density_ordinate_end_match(images, "lin", list(a = 0, b = 1), value)$relation,
                     "undecided", label = value)
  }
  # beyond the union the source's own classification decides (no relation)
  # or the value is outside
  beyond <- .prior_density_ordinate_end_match(images, "lin", list(a = 0, b = 1), 2^-51)
  expect_true(is.null(beyond) || identical(beyond$relation, "outside"))
})

test_that("the side against an end image is decided from its double-double enclosure", {

  # The images of support ends that are no double (log(3), exp(a) for
  # a = log(c) / 2, (log 3)^2, 0.2 + 0.7 log(9), (o + s b)^n) are enclosed far
  # more narrowly than a double (.prior_dd_transform()), so that the double
  # nearest to the image takes the one-sided limit, a double strictly inside
  # the regular value and one outside zero. 8cce5fd1 refused the values within
  # the rounding of such images. The classes of the doubles k = -3, ..., 3
  # from the computed image (O outside, N nearest, I inside) are from mpmath
  # at 60 digits;
  # the heights are the closed forms. Inside neighbours of the ends of a log
  # source (the exp() of its inverse rounding onto the bound) stay refused.
  step <- function(x, k){
    for(i in seq_len(abs(k))){
      e <- floor(log2(abs(x)))
      x <- x + sign(k) * if(sign(k) * sign(x) < 0 && abs(x) == 2^e) 2^(e - 53) else 2^(e - 52)
    }
    x
  }
  check <- function(law, centre, classes, density, limit, label, refusable = FALSE){
    for(k in -3:3){
      x <- step(centre, k)
      class <- substr(classes, k + 4L, k + 4L)
      ordinate <- prior_density_ordinate(law, x)
      where <- sprintf("%s at %a", label, x)
      if(class == "I" && refusable && !isTRUE(ordinate$exact)){
        expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
        next
      }
      expect_true(ordinate$exact, label = where)
      expect_exact_ordinate_right(ordinate, switch(class, "O" = 0, "N" = limit, "I" = density(x)), where)
    }
  }

  # exp_lin(a = log(c) / 2, b = 1 / 2) of B ~ Beta(1, 1) at its upper end
  # exp(a): limit 2 / exp(a), density 2 y / exp(2 a)
  for(c in 2:30){
    a <- log(c) / 2
    law <- .prior_linear_combination_density(list(s = prior("beta", list(1, 1))), c(s = 1), n_grid = 64,
                                             output_transformation = "exp_lin",
                                             output_transformation_arguments = list(a = a, b = .5))
    check(law, exp(a), "IIINOOO", function(y) 2 * y / exp(2 * a), 2 / exp(a), paste("c =", c))
  }

  # o + w log S, S ~ U(l, u): density (1 / (u - l)) s / |w| at s = exp((y - o) / w)
  affine_log <- function(o, w, l, u){
    law <- .prior_linear_combination_density(list(s = prior("uniform", list(l, u)), p = prior("point", list(o))),
                                             c(s = w, p = 1), source_transforms = c(s = "log", p = NA_character_),
                                             n_grid = 64)
    list(law = law, density = function(y) exp((y - o) / w) / ((u - l) * abs(w)))
  }
  case <- affine_log(.2, .7, 5, 9)
  check(case$law, .2 + .7 * log(5), "OOONIII", case$density, 5 / 2.8, "0.2 + 0.7 log(5)", TRUE)
  check(case$law, .2 + .7 * log(9), "IIINOOO", case$density, 9 / 2.8, "0.2 + 0.7 log(9)", TRUE)
  case <- affine_log(.1, -.3, 1, 3)
  check(case$law, .1 - .3 * log(3), "OOOONII", case$density, 3 / .6, "0.1 - 0.3 log(3)", TRUE)
  case <- affine_log(.15, -2.9, 1, 3)
  check(case$law, .15 - 2.9 * log(3), "OOOONII", case$density, 3 / 5.8, "0.15 - 2.9 log(3)", TRUE)
  alone <- .prior_linear_combination_density(list(s = prior("uniform", list(1, 3))), c(s = 1),
                                             source_transforms = c(s = "log"))
  check(alone, log(3), "IIINOOO", function(y) exp(y) / 2, 1.5, "log(3)", TRUE)

  # (log S)^2, S ~ U(2, 3): density s / (2 sqrt(y)), s = exp(sqrt(y)); the
  # computed log(2)^2 lies outside (development served 1.4427 there)
  square <- .prior_linear_combination_density(list(s = prior("uniform", list(2, 3))), c(s = 1),
                                              source_transforms = c(s = "log"), output_transformation = "exp_lin",
                                              output_transformation_arguments = list(a = 0, b = 2))
  density <- function(y) exp(sqrt(y)) / (2 * sqrt(y))
  check(square, log(2)^2, "OOOONII", density, 2 / (2 * log(2)), "log(2)^2", TRUE)
  check(square, log(3)^2, "IIINOOO", density, 3 / (2 * log(3)), "log(3)^2", TRUE)

  # (o + s X)^n, X ~ U(0, t), with an offset: density
  # y^(1/n - 1) / (n s t); the computed (0.1 + 0.7 * 1.7)^n lies one double
  # above the nearest one (development served it as the limit)
  for(case in list(c(.1, .7, 1.7, 2), c(.1, .7, 1.7, 3), c(.3, 1.3, 2.1, 2))){
    o <- case[1]; s <- case[2]; t <- case[3]; n <- case[4]
    raw <- .prior_linear_combination_density(list(x = prior("uniform", list(0, t)), point = prior("point", list(o))),
                                             c(x = s, point = 1), n_grid = 256L)
    law <- transformed_law(raw, c(o, o + s * t), "exp_lin", list(a = 0, b = n))
    density <- function(y) y^(1 / n - 1) / (n * s * t)
    end <- (o + s * t)^n
    check(law, end, if(o == .3) "IIINOOO" else "INOOOOO", density, density(end), paste("upper", o, s, t, n))
    check(law, o^n, "OOONIII", density, density(o^n), paste("lower", o, s, t, n))
  }
})

test_that("a power of an offset end next to a midpoint between doubles is placed exactly", {

  # (0.7 + 3 X)^2, X ~ U(0, 1.1): the upper end (0.7 + 3 * 1.1)^2 of the
  # doubles is 16 + 2^-49 + 2^-104 (exact rationals), 2^-104 above the
  # midpoint between 16 and 16 + 2^-48, so 16 + 2^-48 is the double nearest
  # to it and takes the limit 1 / (3.3 * 2 * 4), 16 lies inside and
  # 16 + 2^-47 outside. The double-double enclosure of the end holds the
  # midpoint (its radius covers the dropped 2^-104), and placed the nearest
  # double outside as an exact zero; the end is now placed by exact
  # products. 8cce5fd1 refused all three, and development served
  # 16 + 2^-47, outside the support, as the limit.
  law <- .prior_linear_combination_density(list(o = prior("point", list(.7)), x = prior("uniform", list(0, 1.1))),
                                           c(o = 1, x = 3), n_grid = 64, output_transformation = "exp_lin",
                                           output_transformation_arguments = list(a = 0, b = 2))
  height <- function(y) 1 / (3 * 1.1) / 2 / sqrt(y)
  expect_exact_value(law, 16, height(16), "16")
  expect_exact_value(law, 16 + 2^-48, height(16), "16 + 2^-48")
  expect_exact_value(law, 16 + 2^-47, 0, "16 + 2^-47")
  position <- .prior_exact_affine_power_position(.7, 3, 1.1, 2, 16 + 2^-48)
  expect_identical(position$sign, 1)
  expect_true(position$nearest)
  expect_false(.prior_exact_affine_power_position(.7, 3, 1.1, 2, 16)$nearest)
  # a negative power: (0.7 + 3 * 1.1)^-1 lies below 1/4 by 2^-56 - 2^-110 + ...,
  # above the midpoint between 1/4 - 2^-55 and 1/4, so 1/4 is nearest
  inverse <- .prior_exact_affine_power_position(.7, 3, 1.1, -1, 1 / 4)
  expect_identical(inverse$sign, 1)
  expect_true(inverse$nearest)
})

test_that("both doubles next to an end image on a midpoint take the end's limit", {

  # Two doubles equally near an end image are both nearest to it and take
  # the one-sided limit, as the written end 0.3 of 0.1 + 2 X, X truncated
  # below at 0.1, does (test-prior-density-ordinate.R); the doubles beyond
  # them are outside (exact rationals). 2^-53 + U(0, 1) under lin(0, 2) ends
  # at 2 + 2^-52: 2 and 2 + 2^-51 take 1/2, 2 + 2^-50 is zero.
  # 94906267^2 = 9007199515875289 lies between the doubles 9007199515875288
  # and 9007199515875290; 3 * 0.3 between 0x1.cccccccccccccp-1 and 0.9;
  # sqrt(1 + 2^-52 + 2^-106) = 1 + 2^-53 between 1 and 1 + 2^-52.
  route <- function(prior, offset, scale, transformation, arguments){
    list(type = "transform", transformation = transformation, arguments = arguments,
         source = list(type = "scalar", prior = prior, offset = offset, scale = scale, source_transform = NULL))
  }
  offset <- route(prior("uniform", list(0, 1)), 2^-53, 1, "lin", list(a = 0, b = 2))
  for(case in list(list(2 - 2^-52, 1 / 2), list(2, 1 / 2), list(2 + 2^-51, 1 / 2), list(2 + 2^-50, 0))){
    ordinate <- .prior_density_route_ordinate(offset, case[[1L]])
    expect_true(ordinate$exact, label = sprintf("%a", case[[1L]]))
    expect_exact_ordinate_right(ordinate, case[[2L]], sprintf("%a", case[[1L]]))
  }
  L <- 94906267
  square <- route(prior("uniform", list(0, L)), 0, 1, "exp_lin", list(a = 0, b = 2))
  for(case in list(list(9007199515875288, 1 / (2 * L^2)), list(9007199515875290, 1 / (2 * L^2)),
                   list(9007199515875292, 0))){
    ordinate <- .prior_density_route_ordinate(square, case[[1L]])
    expect_true(ordinate$exact, label = sprintf("%.17g", case[[1L]]))
    expect_exact_ordinate_right(ordinate, case[[2L]], sprintf("%.17g", case[[1L]]))
  }

  expect_identical(.prior_exact_power_position(L, 2, 9007199515875288), list(sign = -1, nearest = TRUE))
  expect_identical(.prior_exact_power_position(L, 2, 9007199515875290), list(sign = 1, nearest = TRUE))
  expect_identical(.prior_exact_power_position(L, 2, 9007199515875292), list(sign = 1, nearest = FALSE))
  expect_identical(.prior_exact_power_position(c(3, .3), 1, .9), list(sign = 1, nearest = TRUE))
  expect_identical(.prior_exact_power_position(c(3, .3), 1, .9 - 2^-53), list(sign = -1, nearest = TRUE))
  expect_identical(.prior_exact_power_position(c(3, .3), 1, .9 + 2^-53), list(sign = 1, nearest = FALSE))
  expect_identical(.prior_exact_root_position(2^-53, 1, offset = 1 + 2^-52, scale = 2^-53),
                   list(sign = -1, nearest = TRUE))
  expect_identical(.prior_exact_root_position(2^-53, 1 + 2^-52, offset = 1 + 2^-52, scale = 2^-53),
                   list(sign = 1, nearest = TRUE))
  expect_identical(.prior_exact_root_position(2^-53, 1 + 2^-51, offset = 1 + 2^-52, scale = 2^-53),
                   list(sign = 1, nearest = FALSE))
})

test_that("rounded end images below the normal range carry their absolute rounding", {

  # 2^-1074 log(X), X ~ U(1, 2), ends at 2^-1074 log(2), computed as 2^-1074
  # with a relative error bound that underflowed to 0; under lin(0, 2) the
  # round-5 build served 2^-1073, outside the support, as an exact regular
  # ordinate (log density 744). The bound now holds the absolute rounding of
  # results below the normal range, and the values within it are refused:
  # the computed image by the side refusal, the other subnormal values as
  # unknown.
  image <- .prior_density_ordinate_end_image(log(2), FALSE, "lin", list(a = 0, b = 2^-1074), error = 2^-53)
  expect_identical(image$value, 2^-1074)
  expect_gte(image$error, 2^-1075)
  subnormal <- list(type = "transform", transformation = "lin", arguments = list(a = 0, b = 2),
                    source = list(type = "scalar", prior = prior("uniform", list(1, 2)), offset = 0,
                                  scale = 2^-1074, source_transform = "log"))
  for(y in c(2^-1074, 2^-1073, 3 * 2^-1074)){
    ordinate <- .prior_density_route_ordinate(subnormal, y)
    expect_false(ordinate$exact, label = sprintf("%a", y))
    expect_identical(ordinate$behavior, "unknown", label = sprintf("%a", y))
  }
  image <- .prior_density_route_ordinate(subnormal, 2^-1073)
  expect_s3_class(image$provenance$numerical_condition, "BayesTools_numerical_unavailable")
})

test_that("ordinary support-end hypotheses keep their Bayes factors", {

  # A compiled log-intercept formula with S ~ U(1, 3), tested at log(3) (the
  # double nearest to the end): ordinate 1.5 and the Savage-Dickey Bayes
  # factor 1.1998958522 of development; 8cce5fd1 refused both.
  formula <- ~ x
  attr(formula, "log(intercept)") <- TRUE
  compiled <- JAGS_formula(formula, parameter = "ls", data = data.frame(x = c(-1, 0, 1)),
                           prior_list = list(intercept = prior("uniform", list(1, 3)),
                                             x = prior("normal", list(0, .5))))
  draws <- cbind(ls_intercept = seq(1.05, 2.95, length.out = 240), ls_x = seq(.15, .83, length.out = 240)^1.6)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                     formula_design = list(ls = compiled$formula_design))
  samples <- as_mixed_posteriors(fit, parameters = c("ls_intercept", "ls_x"), n_prior_samples = 1024)
  marginal <- marginal_posterior(samples, "ls_x", formula = ~ x, prior_samples = TRUE)
  law <- posterior_metadata(marginal[["0SD"]], "prior_density")
  ordinate <- prior_density_ordinate(law, log(3))
  expect_true(ordinate$exact)
  expect_equal(exp(ordinate$log_density), 1.5, tolerance = 1e-12)
  bf <- suppressWarnings(Savage_Dickey_BF(marginal, null_hypothesis = log(3), silent = TRUE)[["0SD"]])
  expect_equal(as.numeric(bf), 1.1998958522, tolerance = 1e-9)

  # sqrt(0.3 M), M an equal mixture of U(0, 0.3) and U(0, 0.2), at its end
  # 0.3 (exactly sqrt(0.3 * 0.3)): height 1 / 0.3 (half the U(0, 0.3)
  # density 1 / 0.3 times the Jacobian 2), Bayes factor 1.6720375520 of
  # development; 8cce5fd1 refused both. The doubles above 0.3 lie outside.
  mixture <- prior_mixture(list(prior("uniform", list(0, .3)), prior("uniform", list(0, .2))))
  law <- .bt_parameter_prior_density_transformed(mixture, list(type = "sqrt_scale", scale = .3), 256L,
                                                 .prior_linear_density_tail_prob())
  expect_exact_value(law, .3, 1 / .3)
  expect_exact_value(law, .3 - 2^-54, 1 / .3 * (.3 - 2^-54) / .3)
  expect_exact_value(law, .3 + 2^-54, 0)
  draws <- structure(seq(.015, .285, length.out = 240), class = c("marginal_posterior.simple", "marginal_posterior"))
  posterior_metadata(draws, "prior_density") <- law
  posterior_metadata(draws, "atoms") <- posterior_atom_attribute()
  posterior_metadata(draws, "support") <- posterior_support_attribute(c(0, .3))
  expect_equal(as.numeric(Savage_Dickey_BF(draws, .3, silent = TRUE)), 1.6720375520, tolerance = 1e-9)
})

test_that("a rounded inverse at a continuous junction of a convolution is certified", {

  # The density of a convolution X = A + B of terms with bounded densities is
  # Lipschitz continuous, so over the interval of a rounded inverse it is
  # bounded from one exact ordinate (R33), also at the meeting points of the
  # terms' bounds. Under exp(), the sum of two U(0, 1) terms (triangular on
  # [0, 2] with its kink at 1) is reached through the rounded logarithm: at
  # the double exp(1) the interval of the inverse contains the kink, and
  # exp(1 + 1e-12) lies 1e-12 from it; both take the closed form
  # f_X(log(y)) / y (references at 60 digits), and 8cce5fd1 refused them.
  # 1e-13 below the image of the end 2 the density (1.35e-14) varies over the
  # interval by more than the tolerance and stays refused (development served
  # 1.3522711274412263e-14, a relative 5.7e-4 off).
  uniform <- prior("uniform", list(0, 1))
  sum_law <- .prior_linear_combination_density(list(a = uniform, b = uniform), c(a = 1, b = 1))
  exponential <- transformed_law(sum_law, c(0, 2), "exp", NULL)
  references <- c("0x1.5bf0a8b145769p+1" = 0.3678794411714423215955238,
                  "0x1.5bf0a8b146f53p+1" = 0.3678794411707064848278471)
  for(hex in names(references)){
    y <- as.numeric(hex)
    ordinate <- prior_density_ordinate(exponential, y)
    expect_true(ordinate$exact, label = hex)
    expect_lt(abs(exp(ordinate$log_density) / references[[hex]] - 1), 1e-12, label = hex)
  }
  expect_identical(sprintf("%a", exp(1)), "0x1.5bf0a8b145769p+1")
  expect_identical(sprintf("%a", exp(1 + 1e-12)), "0x1.5bf0a8b146f53p+1")
  near_end <- prior_density_ordinate(exponential, exp(2 - 1e-13))
  expect_false(near_end$exact)
  expect_s3_class(near_end$provenance$numerical_condition, "BayesTools_numerical_unavailable")
  for(x in c(.5, 1 + 1e-9, 1.25, 1.75)){
    expect_exact_value(exponential, exp(x), (1 - abs(1 - x)) / exp(x), label = x)
  }

  # the public Bayes factor of the compiled formula intercept + x (both
  # U(0, 1)) at x = 1 under exp(), at exp(1): development's 1.6349411303
  formula <- ~ x
  compiled <- JAGS_formula(formula, parameter = "ls", data = data.frame(x = c(-1, 0, 1)),
                           prior_list = list(intercept = uniform, x = uniform))
  draws <- cbind(ls_intercept = seq(.05, .95, length.out = 240), ls_x = seq(.15, .83, length.out = 240)^1.6)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(draws)), compiled$prior_list,
                                     formula_design = list(ls = compiled$formula_design))
  samples <- as_mixed_posteriors(fit, parameters = c("ls_intercept", "ls_x"), n_prior_samples = 1024)
  marginal <- marginal_posterior(samples, "ls_x", formula = ~ x, prior_samples = TRUE, transformation = "exp")
  ordinate <- prior_density_ordinate(posterior_metadata(marginal[["1SD"]], "prior_density"), exp(1))
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / 0.3678794411714423215955238 - 1), 1e-12)
  bf <- suppressWarnings(Savage_Dickey_BF(marginal, null_hypothesis = exp(1), silent = TRUE)[["1SD"]])
  expect_equal(as.numeric(bf), 1.6349411303, tolerance = 1e-9)

  # a term with an infinite density has no Lipschitz constant, and next to a
  # junction where the density is steep the structural screen keeps its
  # refusal: A ~ Beta(0.5, 1) with U(0, 1) has the cusp 1 - sqrt(x - 1) at 1,
  # and with B ~ Beta(1, 0.5) the pole at 1
  for(other in list(uniform, prior("beta", list(1, .5)))){
    steep <- transformed_law(.prior_linear_combination_density(list(a = prior("beta", list(.5, 1)), b = other),
                                                               c(a = 1, b = 1)), c(0, 2), "exp", NULL)
    for(y in c(exp(1), exp(1 + 1e-12))){
      ordinate <- prior_density_ordinate(steep, y)
      expect_false(ordinate$exact, label = sprintf("%a", y))
      expect_s3_class(ordinate$provenance$numerical_condition, "BayesTools_numerical_unavailable")
    }
  }

  # the variance of an allocation (a scale product of the SD, reached through
  # its rounded square root) keeps the ordinates development served at 0.1,
  # 0.3 and 0.7
  variance <- .prior_allocation_product_density(prior("gamma", list(2, 2)), list(.prior_allocation_share(2, 3, 1, 1)),
                                                n_grid = 256L, square = TRUE)
  served <- c(1.9112959404261025, 0.81887113284653879, 0.31133429522989869)
  for(i in 1:3){
    ordinate <- prior_density_ordinate(variance, c(.1, .3, .7)[i])
    expect_true(ordinate$exact, label = c(.1, .3, .7)[i])
    expect_equal(exp(ordinate$log_density), served[i], tolerance = 1e-10)
  }
})

test_that("the rounded-inverse check of a numerical leaf reuses the served ordinate", {

  # The variance of an allocation is reached through the rounded square root
  # of its scale product. The check of the density over the interval of the
  # exact inverse takes the source ordinate already served at the computed
  # inverse and evaluates the two ends in one batched quadrature (R35):
  # one quadrature ordinate of the scale product per value, where 8cce5fd1
  # evaluated three more ordinates for the check.
  variance <- .prior_allocation_product_density(prior("gamma", list(2, 2)), list(.prior_allocation_share(2, 3, 1, 1)),
                                                n_grid = 256L, square = TRUE)
  calls <- new.env()
  calls$ordinate <- 0L
  calls$batch <- 0L
  namespace <- asNamespace("BayesTools")
  suppressMessages({
    trace(".prior_scale_product_ordinate", tracer = function() calls$ordinate <- calls$ordinate + 1L,
          where = namespace, print = FALSE)
    trace(".prior_density_route_quadrature_density", tracer = function() calls$batch <- calls$batch + 1L,
          where = namespace, print = FALSE)
  })
  on.exit(suppressMessages({
    untrace(".prior_scale_product_ordinate", where = namespace)
    untrace(".prior_density_route_quadrature_density", where = namespace)
  }), add = TRUE)
  ordinate <- prior_density_ordinate(variance, .3)
  expect_true(ordinate$exact)
  expect_equal(exp(ordinate$log_density), 0.81887113284653879, tolerance = 1e-10)
  expect_identical(calls$ordinate, 1L)
  expect_identical(calls$batch, 1L)
})

test_that("the rounded-inverse check of convolutions and conditional normals takes their exact ordinates", {

  # Only the batched values of a scale product are certified against the
  # acceptance criterion of ordinates; those of conditional normals and
  # convolutions never are, so the bound over the interval of a rounded
  # inverse takes their exact ordinates (as 8cce5fd1 did). 11dc774b sent them
  # through the batch and refused, among others, tanh of the formula levels of
  # a model-averaged fit at interior values (test-JAGS-marginal-distributions.R).
  # A conditional normal a + s b (a, b ~ N(0, 1), s ~ Gamma(3, 2)) under tanh:
  # at y its density is f(atanh(y)) / (1 - y^2), f(x) the integral of the
  # N(0, 1 + s^2) density over s (stats::integrate, relative 1e-12).
  multiplied <- prior("normal", list(0, 1))
  attr(multiplied, "multiply_by") <- "s"
  priors <- list(a = prior("normal", list(0, 1)), b = multiplied, s = prior("gamma", list(3, 2)))
  law <- .prior_linear_combination_density(priors, c(a = 1, b = 1))
  source <- .prior_density_route_from_adaptive(attr(law, "adaptive_evaluation", exact = TRUE))
  expect_identical(source$type, "conditional_normal")
  hyperbolic <- list(type = "transform", transformation = "tanh", arguments = list(), source = source)
  for(y in c(-.7, .3, .8)){
    x <- atanh(y)
    reference <- stats::integrate(function(s) stats::dnorm(x, 0, sqrt(1 + s^2)) * stats::dgamma(s, 3, 2),
                                  0, Inf, rel.tol = 1e-12)$value / (1 - y^2)
    ordinate <- .prior_density_route_ordinate(hyperbolic, y)
    expect_true(ordinate$exact, label = paste("tanh of a conditional normal at", y))
    expect_exact_ordinate_right(ordinate, reference, paste("tanh of a conditional normal at", y))
  }
  # A model mixture of the convolutions U(0, 1) + U(0, 1) and U(0, 1) + U(0, 2)
  # under exp: inside a mixture the components' bounds have no ordinate of
  # the caller, and the convolution's Lipschitz bound takes the exact ordinate
  # at the midpoint. At y = exp(0.7), t = log(y), the density is
  # (t / 2 + t / 4) / y (closed forms).
  context <- .prior_density_model_mixture_context(
    list(x = list(prior("uniform", list(0, 1)), prior("uniform", list(0, 1))),
         z = list(prior("uniform", list(0, 1)), prior("uniform", list(0, 2)))),
    c("x", "z"))
  mixture <- .prior_density_from_context(context, c(x = 1, z = 1), output_transformation = "exp")
  for(t in c(.3, .7)){
    y <- exp(t)
    expect_exact_value(mixture, y, .75 * log(y) / y, label = paste("exp of a convolution mixture at", y))
  }
})
