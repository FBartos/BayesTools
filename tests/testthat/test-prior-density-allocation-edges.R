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
  # did not say which values were certified.
  tolerance <- .prior_linear_density_refinement_tolerance()$relative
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
    expect_gt(sum(certified), length(x) - 3L, label = info)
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
      }else{
        expect_identical(height[i], .prior_density_route_density(route, x[i]), label = paste(info, x[i]))
      }
    }
  }
})

test_that("a stored grid value certified at the reviewer's upper-tail knot is right to the tolerance", {

  # Gamma(7, 20) truncated to [0.13, 0.41] times sqrt(3 S_1 S_2), shares
  # Beta(1.025, 2.2) and Beta(20, 0.15), squared: at its last stored value
  # 0.50393255924863423 the stored height and the public exact ordinate
  # differed by 1.8e-8 relative, both within the tolerance 1e-4 of exact
  # ordinates of the value 8.0243011240700258e-8 of a 65-digit integration
  # (mpmath; the reviewer's high-precision.py,
  # .work/tmp/alloc-edges/review1). The stored value is certified, and both
  # agree with it to the tolerance.
  reference <- 8.0243011240700258e-8
  density <- .prior_allocation_product_density(
    prior("gamma", list(7, 20), list(.13, .41)),
    list(.prior_allocation_share_product(c(1.025, 20), c(2.2, .15), 3, 1)), square = TRUE, tail_prob = .001)
  knot <- which(density$density$x == 0.50393255924863423)
  expect_length(knot, 1L)
  expect_true(density$density$certified[knot])
  stored <- density$density$y[knot] * density$density$mass
  expect_lt(abs(stored / reference - 1), 1e-4)
  ordinate <- prior_density_ordinate(density, density$density$x[knot])
  expect_true(ordinate$exact)
  expect_lt(abs(exp(ordinate$log_density) / reference - 1), 1e-4)
  expect_lt(abs(stored / exp(ordinate$log_density) - 1), 1e-4)
})

test_that("stored display estimates whose ordinates are refused are marked and agree with an independent value", {

  # The reviewer's case (.work/tmp/alloc-edges/review1): the variance
  # V = 3 T^2 S_1 S_2 of a Beta(2, 0.49) scale T with shares Beta(2, 1) and
  # Beta(3, 1). Its public ordinates at the stored values are refused, and the
  # stored heights are display estimates (2.0 min to build, as on 28aba7fb).
  # The reference is independent of the package: P = S_1 S_2 has the density
  # 6 p (1 - p), so f(v) = int_{sqrt(v/3)}^1 f_P(v / (3 t^2)) / (3 t^2) f_T(t) dt,
  # integrated in u with 1 - t = (1 - sqrt(v/3)) u^(1/0.49), which removes the
  # singularity of f_T at 1; it agrees with a 50-digit mpmath integration
  # (.work/tmp/alloc-edges/fix1/item7/hp_beta049.py) to 1.1e-10 relative at
  # the three values below. The display tolerance 1e-3 is a plotting
  # resolution; the measured errors are 8.9e-12, 1.5e-9 and 3.3e-6.
  reference <- function(v){
    span <- 1 - sqrt(v / 3)
    integrand <- function(u){
      t <- 1 - span * u^(1 / .49)
      p <- v / (3 * t^2)
      6 * p * (1 - p) / (3 * t^2) * t * span^.49 / (.49 * beta(2, .49))
    }
    stats::integrate(integrand, 0, 1, rel.tol = 1e-12)$value
  }
  density <- .prior_allocation_product_density(
    prior("beta", list(2, .49)),
    list(.prior_allocation_share_product(c(2, 3), c(1, 1), 3, 1)), square = TRUE, tail_prob = .001)
  grid <- density$density
  expect_length(grid$certified, length(grid$x))
  stored <- grid$y * grid$mass
  positive <- which(grid$x > 0)
  relative <- vapply(positive, function(i) stored[i] / reference(grid$x[i]) - 1, numeric(1))
  expect_lt(max(abs(relative)), 1e-3)
  expect_lt(max(c(0, abs(relative[grid$certified[positive]]))), 1e-4)

  for(value in c(0.011764703970855141, 0.99999983752268695, 2.9999995125680607)){
    knot <- which(grid$x == value)
    expect_length(knot, 1L)
    expect_false(grid$certified[knot], label = paste("certified at", value))
    ordinate <- prior_density_ordinate(density, value)
    expect_false(ordinate$exact, label = paste("exact at", value))
    expect_true(is.na(ordinate$log_density), label = paste("log density at", value))
    expect_true(is.character(ordinate$reason) && nzchar(ordinate$reason), label = paste("reason at", value))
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
  # of the integrand at the image is not resolved there. The double beyond
  # the end 4 of the variance's support (16 below), an image that is a
  # double, is outside the support: its density is an exact zero.
  expect_neighbour <- function(density, neighbour, outside, label){
    ordinate <- prior_density_ordinate(density, neighbour)
    if(outside){
      expect_true(ordinate$exact, label = label)
      expect_identical(ordinate$log_density, -Inf, label = label)
    }else{
      expect_false(ordinate$exact, label = label)
      expect_match(prior_ordinate_status(density, neighbour)$reason, "image of a truncation bound of the scale prior",
                   fixed = TRUE, label = label)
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
        expect_neighbour(density, neighbour, square && sd == 2 && neighbour > x, paste(label, neighbour))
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
          expect_neighbour(density, neighbour, square && sd == 4 && neighbour > x, paste(label, neighbour))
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
    expect_match(reason_of(ordinate), paste0("jumps at the requested value.*limit ", format(signif(law$limits[1L], 6L)),
                                         " below to ", format(signif(law$limits[2L], 6L)), " above"), label = name)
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
  # next to 1 counted the piece that ends there (0.8 and 0.4)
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
    expect_match(reason_of(ordinate), paste0("jumps at the requested value.*limit ", .25 * factor,
                                         " below to ", .5 * factor, " above"), label = name)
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
  # the default plot, which 48862e58 did not draw). The finite-ended U(1, 2) times sqrt(U(0, 1)) gets none; its plot
  # on [0, 2] with 64 points has 62 values instead of the 61 of 48862e58
  # because the density at the corner 2, unavailable there, is now its limit
  # 0, so the value 1e-6 inside the bound is no longer added and the equally
  # spaced grid takes one value more (with the same heights). That grid misses
  # the peak 1, so the vertex of its parabola is added, one unit in the last
  # place below the corner 1, where the value is refused: the curve leaves it
  # out with a warning (48862e58 warned of the end 2 instead).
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
  unresolved <- NULL
  uniform_plot <- withCallingHandlers(
    .prior_linear_density_to_plot_data(uniform, n_points = 64, x_range = c(0, 2)),
    BayesTools_prior_curve_unavailable = function(condition){
      unresolved <<- condition$unresolved_values
      invokeRestart("muffleWarning")
    }
  )
  expect_true(all(abs(unresolved - 1) <= 4 * .Machine$double.eps))
  if(windows){
    expect_length(uniform_plot$density$x, 62L)
    expect_identical(unresolved, 1 - 2^-53)
    expect_identical(hash(uniform_plot), "3f06ffb7")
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
