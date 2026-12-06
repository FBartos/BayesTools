# The stored grid of an allocation product density covers its continuous
# probability: the trapezoid of y * mass over [x_1, x_n] against the
# structural probability of that interval (the route's region probability,
# atoms at x_1 excluded). Where the density is monotone between consecutive
# values, the probability of each segment lies between its lower and upper
# rectangles (the smaller and the larger height times the spacing), so the
# trapezoid, their average, errs by at most half their difference; summed,
# (upper - lower) / 2. A density infinite next to x_1 widens the first
# segment's bracket by its large first height, as it should: the grid does
# not resolve the probability there. The heights add their relative error
# (at most 1e-4 where certified) and the probability its own.
expect_stored_grid_coverage <- function(density, info){

  grid <- density$density
  route <- .prior_density_route_from_adaptive(attr(density, "adaptive_evaluation", exact = TRUE))
  x <- grid$x
  y <- grid$y * grid$mass
  n <- length(x)
  width <- diff(x)
  lower <- sum(pmin(y[-1L], y[-n]) * width)
  upper <- sum(pmax(y[-1L], y[-n]) * width)
  region <- function(lower, upper){
    .prior_density_route_region(route, list(
      intervals = .prior_region_intervals(lower, upper),
      indicator = function(v) v > lower & v < upper
    ))$probability
  }
  probability <- tryCatch(region(x[1L], x[n]), BayesTools_numerical_condition = function(condition){
    # x_n is the end of the support within its rounding (a point scale times
    # shares), whose side is open: no probability lies above it, so the
    # interval holds all the probability above x_1
    expect_identical(region(x[n] * (1 + 1e-9), Inf), 0, label = info)
    region(x[1L], Inf)
  })
  expect_lte(abs((lower + upper) / 2 - probability), (upper - lower) / 2 + 1e-4 * probability, label = info)
}
