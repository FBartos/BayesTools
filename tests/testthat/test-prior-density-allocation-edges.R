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
