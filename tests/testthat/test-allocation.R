allocated <- function(..., blocks, draws = 200) {
  program <- bt_program()
  parts <- bt_variance_allocation(program, list(...), blocks, function(node, id) {
    list(node = program$primitive(id, node$sd), relative = "1", unit = "sigma")
  })
  set.seed(1)
  sampled <- vapply(names(program$priors), function(id) {
    open <- stats::runif(draws) < (if (is.null(program$nulls[[id]])) 1 else program$priors[[id]]$weight)
    ifelse(open, bt_quantile(program$priors[[id]], stats::runif(draws)), 0)
  }, numeric(draws))
  values <- bt_program_values(program, sampled)
  list(parts = parts, program = program, draws = sampled,
       variance = function(id) vapply(parts[[id]]$sources, function(x) values[[x$node]]^2, numeric(draws)))
}
half_normal <- prior("normal", list(0, 1), list(0, Inf))

test_that("nested allocations divide one variance", {
  out <- allocated(
    random_variance_allocation("root", c(shared = "shared", direct = "c"), sd = half_normal, weights = c(direct = 2, shared = 1)),
    random_variance_allocation("sub", c(first = "a", second = "b"), parent = allocation_ref("root", "shared")),
    random_variance_allocation("axes", "a", target = "sd_component", parent = allocation_ref("sub", "first")),
    blocks = list(a = c("intercept", "x", "x"), b = "intercept", c = "intercept", free = "intercept"))
  expect_setequal(names(out$parts), c("a", "b", "c"))
  expect_equal(out$variance("a")[, 2], out$variance("a")[, 3])
  expect_equal(rowSums(cbind(out$variance("a")[, 1:2], out$variance("b"), out$variance("c"))), out$draws[, "alloc1sd"]^2)
  expect_identical(out$parts$a$sources[[1]]$unit, "sigma")
  # The weights follow the names of the children.
  expect_equal(out$program$priors$alloc1part1$parameters, list(alpha = 1, beta = 2))
  # The relative SD has the same share.
  values <- bt_program_values(out$program, out$draws)
  expect_equal(values[[out$parts$b$sources[[1]]$relative]] * out$draws[, "alloc1sd"], sqrt(drop(out$variance("b"))))
})

test_that("a mean-variance split keeps the average of the variances", {
  out <- allocated(random_variance_allocation("axes", "a", sd = half_normal, target = "sd_component", scale = "mean_variance"),
                   blocks = list(a = c("x", "y", "z")))
  expect_equal(rowMeans(out$variance("a")), out$draws[, "alloc1sd"]^2)
  out <- allocated(random_variance_allocation("blocks", c("a", "b"), sd = half_normal, scale = "mean_variance"), blocks = list(a = "sd", b = "sd"))
  expect_equal(drop(out$variance("a") + out$variance("b")) / 2, out$draws[, "alloc1sd"]^2)
})

test_that("the function of the root SDs is checked", {
  split <- random_variance_allocation("root", c("a", "b"), sd = half_normal)
  for (root in list(NULL, list(), list(node = c("s", "t")), list(node = "s + t"), list(node = "s", relative = "s + t"),
                    list(node = "s", relative = c("s", "t")), list(node = "s", relative = "-1"),
                    list(node = "s", relative = "Inf"), list(node = "s", relative = "s[ ]"), list(node = "s", relative = 0))) {
    expect_error(bt_variance_allocation(bt_program(), split, list(a = "sd", b = "sd"), function(node, id) root), "name of its node",
                 class = "BayesTools_allocation_error")
  }
  # The SD can come from elsewhere.
  parts <- bt_variance_allocation(bt_program(), random_variance_allocation("root", c("a", "b")), list(a = "sd", b = "sd"),
                                  function(node, id) list(node = "tau[1]"))
  expect_setequal(names(parts), c("a", "b"))
  for (relative in list("1", "0.5", "tau[1]", "tau[1, 2]", .5)) {
    parts <- bt_variance_allocation(bt_program(), split, list(a = "sd", b = "sd"), function(node, id) list(node = "s", relative = relative))
    expect_true(is.character(parts$a$sources[[1]]$relative))
  }
})

test_that("gates remove or redistribute the variance of their components", {
  for (action in c("remove", "redistribute")) {
    out <- allocated(random_variance_allocation("root", c("a", "b"), sd = half_normal, inclusion = list(a = .5, b = .5), gate_action = action),
                     random_variance_allocation("sub", c("c", "d"), parent = allocation_ref("root", "b"), inclusion = list(d = .5)),
                     blocks = list(a = "sd", c = "sd", d = "sd"))
    expect_identical(lapply(out$parts, `[[`, "path"), list(a = "root: a", c = "root: b", d = c("root: b", "sub: d")))
    open <- out$draws[, c("alloc1gate1", "alloc1gate2", "alloc2gate2")] == 1
    share <- out$draws[, "alloc1part1"]
    kept <- cbind(share * open[, 1], (1 - share) * open[, 2])
    if (action == "redistribute") kept <- kept / pmax(rowSums(kept), .Machine$double.xmin)
    expect_equal(drop(out$variance("a")), kept[, 1] * out$draws[, "alloc1sd"]^2)
    inner <- cbind(out$draws[, "alloc2part1"], (1 - out$draws[, "alloc2part1"]) * open[, 3])
    expect_equal(cbind(out$variance("c"), out$variance("d")), kept[, 2] * inner * out$draws[, "alloc1sd"]^2, ignore_attr = TRUE)
  }
})

test_that("allocations that do not form a tree are refused", {
  refuse <- function(..., blocks = list(a = "sd", b = "sd"), message) {
    expect_error(allocated(..., blocks = blocks), message, class = "BayesTools_allocation_error")
  }
  root <- function(...) random_variance_allocation("root", ..., sd = half_normal)
  refuse(root(c("a", "c")), message = "Unknown allocation block")
  refuse(root(c("a", "b")), random_variance_allocation("other", c("a", "b"), sd = half_normal), message = "multiple owners")
  refuse(root(c("a", "b")), random_variance_allocation("sub", "a", parent = allocation_ref("root", "z"), inclusion = list(a = .5)),
         message = "Unresolved parent")
  refuse(root(c("a", "b"), weights = 1:3), message = "one weight per")
  refuse(root(c("a", "b"), inclusion = list(z = .5)), message = "component labels")
  refuse(root("a"), message = "one-component")
  refuse(root(c("a", "b")), blocks = list(a = c("x", "y"), b = "sd"), message = "sd_component")
})

test_that("the tree of an allocation lists the splits in the order of their visit", {
  tree <- bt_allocation_tree(list(
    random_variance_allocation("root", c(a = "a", rest = "rest"), sd = half_normal, weights = c(rest = 2, a = 1), inclusion = list(rest = prior("beta", list(1, 3)))),
    random_variance_allocation("sub", c("b", "c"), parent = allocation_ref("root", "rest"), scale = "mean_variance")
  ), list(a = "sd", b = "sd", c = "sd"))
  expect_identical(vapply(tree, function(x) x$node$name, ""), c("root", "sub"))
  expect_identical(lapply(tree, `[[`, "split"), list(c(0L, 2L), c(0L, 0L)))
  expect_identical(vapply(tree, `[[`, 0L, "parent"), 0:1)
  expect_equal(tree[[1]]$weights, c(1, 2))
  expect_equal(tree[[1]]$inclusion, c(rest = .25))
  expect_equal(vapply(tree, `[[`, 0, "multiplier"), c(1, 2))
  expect_error(bt_allocation_tree(random_variance_allocation("root", c("a", "b"), sd = half_normal, inclusion = list(a = half_normal)), list(a = "sd", b = "sd")),
               class = "BayesTools_allocation_error")
  expect_equal(bt_allocation_weights(prior("dirichlet", list(c(b = 2, a = 1))), c("a", "b")), c(1, 2))
})

test_that("a seed applies to one expression", {
  set.seed(4)
  before <- .Random.seed
  first <- bt_with_seed(-2, stats::rnorm(2))
  expect_identical(.Random.seed, before)
  expect_identical(bt_with_seed(-2, stats::rnorm(2)), first)
  expect_identical(bt_with_seed(NULL, stats::rnorm(1)), {set.seed(4); stats::rnorm(1)})
  expect_error(bt_with_seed(1:2, 1), "integer seed", class = "bt_error")
})

test_that("a program can have several sets of allocations", {
  program <- bt_program()
  split <- function(blocks) bt_variance_allocation(program, random_variance_allocation("root", blocks, sd = half_normal),
                                                   stats::setNames(rep(list("intercept"), 2), blocks), function(node, id) list(node = program$primitive(id, node$sd)))
  parts <- c(split(c("a", "b")), split(c("c", "d")))
  expect_true(all(c("alloc1sd", "alloc2sd", "alloc1part1", "alloc2part1") %in% names(program$priors)))
  expect_identical(anyDuplicated(vapply(parts, function(x) x$sources[[1L]]$node, "")), 0L)
})

test_that("a parameter can have the name of a function of the expressions", {
  program <- bt_program(list(logit = prior("normal", list(0, 1)), zi = prior("beta", list(1, 1))))
  one <- program$define("logit + 1")
  two <- program$define("logit(zi)")
  values <- bt_program_values(program, cbind(logit = c(-1, 1), zi = c(.25, .75)))
  expect_equal(values[[one]], c(0, 2))
  expect_equal(values[[two]], stats::qlogis(c(.25, .75)))
})
