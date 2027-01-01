test_that("a Gaussian gate, slope and cluster effects have the dense posterior moments", {
  y <- c(.7, -.1, .2, .5, 1, -.4)
  X <- cbind(1, c(1, -1, .5, 0, 1, -1))
  v <- c(.15, .35, .2, .18, .4, .25)
  z <- c(-.4, .2, .5, -.8, .2, .7)
  u <- c(.5, .2, .4, .7, .3, .6)
  id <- rep(1:2, 3)
  m <- bt_model("model {
    e[1] <- first
    e[2] <- second
    for (i in 1:6) {
      prec[i] <- 1 / v[i]
      eta[i] <- X[i,1]*a + X[i,2]*b + z[i]*slope + u[i]*e[id[i]]
      y[i] ~ dnorm(eta[i], prec[i])
    }
  }", list(y = y, X = X, v = v, z = z, u = u, id = id),
    list(a = prior("normal", list(.3, .5)), b = prior("normal", list(-.2, .7), prior_weights = 2),
         slope = prior("normal", list(0, .6)), first = prior("normal", list(0, 1)),
         second = prior("normal", list(0, 1))), nulls = list(b = prior("point", list(0))))
  slab <- Filter(function(s) s$id == "b" && !is.null(s$law), m$sites)[[1]]$node
  nodes <- c("a", slab, unname(m$gates["b"]), "slope", "first", "second")
  roles <- c("intercept", "coefficient", "indicator", "bias_slope", "innovation", "innovation")
  sites <- Map(function(site, role) {
    site$role <- role
    site$scale <- .5
    site
  }, m$sites[nodes], roles)
  plan <- bt_sampler_program(m, list(list(method = "GaussianJoint", nodes = nodes)), sites,
    gaussian = list(ids = c("a", "b"), nodes = nodes[1:2], index = 1:2, X = m$data$X, y = y,
                    fixed_offset = numeric(6), mean = c(.3, -.2), sd = c(.5, .7), group = 0:1,
                    slope = z, innovations = nodes[5:6], loading = "u[]", membership = id))

  # Integrate all five coordinates at once, then condition the joint Normal on y.
  conditional <- function(on) {
    A <- cbind(X, z, u * (id == 1), u * (id == 2))
    mu <- c(.3, -.2 * on, 0, 0, 0)
    V <- diag(c(.5, .7 * on, .6, 1, 1)^2)
    C <- diag(v) + A %*% V %*% t(A)
    r <- y - A %*% mu
    gain <- V %*% t(A) %*% solve(C)
    center <- drop(mu + gain %*% r)
    second <- V - gain %*% A %*% V + tcrossprod(center)
    list(mass = 2^on * exp(-sum(r * solve(C, r)) / 2) / sqrt(det(C)),
         moments = c(on, center, diag(second), second[1, 5]))
  }
  off <- conditional(0)
  on <- conditional(1)
  p <- on$mass / (off$mass + on$mass)
  target <- (1 - p) * off$moments + p * on$moments

  fit <- bt_fit(plan, chains = 2L, sample = 6000L, burnin = 200L, adapt = 100L, seed = 127L)
  draws <- as.matrix(fit$population)[, c("a", "b", "slope", "first", "second")]
  moments <- cbind(fit$events[, "b"], draws, draws^2, draws[, "a"] * draws[, "second"])
  se <- apply(moments, 2, bt_mean_mcse, chain = bt_sample_info(fit$population)$chain)
  error <- abs(colMeans(moments) - target) / se
  expect_lt(max(error), 6, label = paste("largest error in MCSE units at moment", which.max(error)))
})

test_that("affine combinations of interaction cells use the shared coefficient", {
  data <- expand.grid(f = factor(c("a", "b")), g = factor(c("u", "v")))
  design <- bt_design(~ f * g, data, contrast = "meandif")
  cells <- bt_term_cells(design, "f:g")
  resolve <- function(label) {
    row <- bt_resolve_cell(label, cells$cells)
    list(weights = c(beta = cells$block[row, 1]), offset = 3)
  }
  # Each binary contrast is (-1, 1). The interaction is positive on the diagonal.
  value <- bt_affine("2*f[a]:g[u] - (f[a]:g[v] + f[b]:g[u])/2", resolve)
  expect_equal(c(value$offset, unname(value$weights)), c(3, 3))
})
