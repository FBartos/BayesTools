# y ~ x + f + (1 + x | g) + (1 | h) with a budget over all terms
budget_model <- function(r2, random = TRUE, terms = c(x = .6, f = .5), contrast = "meandif") {
  set.seed(1)
  data <- data.frame(x = stats::rnorm(60), f = factor(rep_len(c("a", "b", "c"), 60)))
  g <- rep(1:10, 6)
  h <- rep(1:5, each = 12)
  y <- .5 * data$x + stats::rnorm(10, 0, .7)[g] + stats::rnorm(60)
  design <- bt_design(~ x + f, data, contrast = contrast)
  p <- bt_program(list(sigma = prior("lognormal", list(0, 1))))
  budget <- bt_r2_budget(p, r2, design, terms,
                         if (random) list(g = c("random_intercept", "x"), h = "random_intercept") else list())
  p$primitive("intercept", prior("normal", list(0, 2)))
  coefficients <- c(p$define("coefficient1"), unlist(lapply(names(terms), function(term) bt_r2_coefficients(p, budget, term, "sigma"))))
  groups <- list(g = list(Z = design$matrix[, 1:2], group = g), h = list(Z = design$matrix[, 1, drop = FALSE], group = h))
  gaussian <- list(coefficients = coefficients, sd = "sigma")
  sd <- character()
  if (random) {
    # The variance of a random slope is relative to the mean square of x.
    moment <- c(1, mean(design$matrix[, 2]^2), 1)
    sd <- vapply(1:3, function(i) p$define(sprintf("sqrt(%s / %.17g)", budget$leaves$variance[!is.na(budget$leaves$block)][i], moment[i])), "")
    zero <- p$define("0")
    gaussian$loadings <- list(g = matrix(c(sd[1], zero, zero, sd[2]), 2), h = matrix(sd[3]))
  }
  gaussian$likelihood <- bt_gaussian(design, y, random = if (random) groups else list())
  bind <- function(joint = NULL) bt_regression(design, bt_program_code(p), list(), p$priors, p$nulls, gaussian = gaussian, gate_prior = joint)
  model <- bind()
  joint <- bt_r2_gate_prior(model, budget)
  if (!is.null(joint)) model <- bind(joint)
  list(model = model, budget = budget, program = p, design = design, coefficients = coefficients, sd = sd,
       moment = if (random) moment)
}

# Independent prior draws of all coordinates and the quantities that follow
budget_draws <- function(case, n) {
  model <- case$model
  x <- vapply(names(model$priors), function(id) if (id == "sigma") rep(1, n) else bt_rng(model$priors[[id]], n), numeric(n))
  open <- if (length(model$gates)) bt_gate_draws(model$gate_prior, n)
  for (id in colnames(open)) x[!open[, id], model$groups[colnames(x)] %in% id | colnames(x) == id] <- 0
  states <- bt_r2_states(case$budget, if (is.null(open)) matrix(TRUE, n, 0) else open)
  list(values = bt_program_values(case$program, x, case$design), states = states)
}
