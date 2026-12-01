skip_if_not_test_profile("unit")

# What a closing gate does to the variance of its component: removal keeps the
# preallocated variances of the open components (T^2 I_j w_j), redistribution
# divides the incoming variance among them (T^2 I_j w_j / s, s = sum_k I_k w_k,
# and 0 when s = 0). The references are hand arithmetic, direct enumeration of
# the gate states and base-R simulation, independent of the package helpers.

.ga_data <- data.frame(
  study = factor(c("s1", "s1", "s2", "s2")),
  paper = factor(c("p1", "p2", "p1", "p2")),
  drug  = factor(c("a", "b", "b", "a"))
)

.ga_formula <- function(prior_random, blocks = c("study", "drug")){
  JAGS_formula(
    formula = stats::as.formula(paste(
      "~ 1 +",
      paste0("random(1 | ", blocks, ", name = '", blocks, "', covariance = 'diag')",
             collapse = " + ")
    )),
    parameter = "mu",
    data = .ga_data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random
  )
}

# A fit whose draws are 'draws' (named vectors of fitted coordinates); the
# other monitored allocation coordinates are 0.5.
.ga_fit <- function(result, draws){
  n <- length(draws[[1L]])
  columns <- unique(c("mu_intercept", unlist(lapply(
    result$formula_design$random_allocations,
    function(allocation){
      c(if(is.null(allocation$parent)) allocation$source_node,
        if(!is.null(allocation$weight_name)){
          paste0(allocation$weight_name, "[", seq_len(allocation$n_targets), "]")
        },
        vapply(allocation$inclusion, `[[`, character(1), "indicator_name"))
    }
  ), use.names = FALSE)))
  samples <- matrix(0.5, n, length(columns), dimnames = list(NULL, columns))
  for(column in intersect(names(draws), columns)){
    samples[, column] <- draws[[column]]
  }
  .parameter_catalog_test_fit(
    coda::mcmc.list(coda::mcmc(samples)),
    result$prior_list,
    formula_design = list(mu = result$formula_design)
  )
}

.ga_selection <- function(fit, name){
  parameter_catalog_resolve(parameter_catalog(fit), name)
}

.ga_values <- function(fit, name){
  as.numeric(as.matrix(parameter_draws(fit, .ga_selection(fit, name))))
}

.ga_one_level <- function(action, inclusion = list(study = prior("spike", list(.3)),
                                                   drug  = prior("spike", list(.7))),
                          sd = prior("gamma", list(2, 2)), alpha = c(2, 3)){
  allocation <- random_variance_allocation(
    name = "total", terms = c(study = "study", drug = "drug"), sd = sd,
    weights = prior("dirichlet", list(alpha = alpha)), inclusion = inclusion
  )
  if(!is.null(action)){
    allocation$gate_action <- action
  }
  .ga_formula(prior_random(allocation = allocation))
}

.ga_draws <- function(gates, source = sqrt(10), weights = c(.6, .4),
                      prefix = "mu__xRE_ALLOCx_total__"){
  n <- nrow(gates)
  out <- list(
    rep(source, length.out = n),
    rep(weights[[1L]], n),
    rep(weights[[2L]], n)
  )
  names(out) <- paste0(prefix, c("allocation_sd", "weight[1]", "weight[2]"))
  for(component in colnames(gates)){
    out[[paste0(prefix, "include_", component, "_indicator")]] <- gates[, component]
  }
  out
}

.ga_max_abs <- function(a, b){
  a <- unname(a)
  b <- unname(b)
  stopifnot(identical(is.na(a), is.na(b)))
  max(c(0, abs(a - b)), na.rm = TRUE)
}

# The summary quantities of the one-level fixture against the variances of
# 'reference' (draws x components) and 'total' (variance of the realized
# total), with the realized shares 'share' (NA where undefined).
.ga_expect_one_level <- function(fit, reference, total, share, info){
  components <- c("study", "drug")
  nodes <- paste0("mu__xREx__", components, "_intercept")
  draws <- as.matrix(fit$mcmc[[1L]])
  evaluated <- JAGS_evaluate_deterministic(fit, draws, nodes = nodes)
  prepared <- JAGS_deterministic_evaluator(fit, nodes = nodes)(draws)
  expect_lt(.ga_max_abs(unname(evaluated^2), reference), 1e-12, label = info)
  expect_identical(prepared, evaluated, label = info)
  for(j in seq_along(components)){
    sd <- .ga_values(fit, paste0("(mu) ", components[[j]], ": sd(intercept)"))
    variance <- .ga_values(fit, paste0("(mu) ", components[[j]], ": var(intercept)"))
    expect_lt(.ga_max_abs(sd, sqrt(reference[, j])), 1e-12, label = info)
    expect_lt(.ga_max_abs(variance, reference[, j]), 1e-12, label = info)
    proportion <- .ga_values(fit, paste0("(mu) total: var_prop(", components[[j]], ")"))
    expect_lt(.ga_max_abs(proportion, share[, j]), 1e-12, label = info)
    states <- parameter_gate_states(fit, .ga_selection(fit, paste0("(mu) total: var_prop(", components[[j]], ")")))
    expect_identical(states$defined, !is.na(share[, j]), label = info)
  }
  expect_lt(.ga_max_abs(.ga_values(fit, "(mu) total: sd_total"), sqrt(total)), 1e-12, label = info)
  expect_lt(.ga_max_abs(.ga_values(fit, "(mu) total: var_total"), total), 1e-12, label = info)
}

test_that("random_variance_allocation() validates and stores the gate action", {

  inclusion <- list(study = prior("spike", list(.5)))
  default <- random_variance_allocation(
    "total", terms = c("study", "drug"), sd = prior("gamma", list(2, 2)),
    inclusion = inclusion
  )
  expect_identical(default$gate_action, "remove")
  redistribute <- random_variance_allocation(
    "total", terms = c("study", "drug"), sd = prior("gamma", list(2, 2)),
    inclusion = inclusion, gate_action = "redistribute"
  )
  expect_identical(redistribute$gate_action, "redistribute")
  expect_error(
    random_variance_allocation("total", terms = c("study", "drug"),
                               sd = prior("gamma", list(2, 2)), gate_action = "drop"),
    "'arg' should be one of",
    fixed = TRUE
  )
  expect_error(
    random_variance_allocation("split", terms = "study", target = "sd_component",
                               sd = prior("gamma", list(2, 2)),
                               gate_action = "redistribute"),
    "'gate_action = \"redistribute\"' is supported only with target = \"block\".",
    fixed = TRUE
  )
  # a declaration edited after construction is validated by prior_random()
  broken <- redistribute
  broken$gate_action <- "drop"
  expect_error(prior_random(allocation = broken),
               "Variance allocation 'total' is invalid:", fixed = TRUE)
  # a stored declaration without the field (before the option) removes
  legacy <- default
  legacy$gate_action <- NULL
  expect_identical(BayesTools:::.bt_random_variance_allocation_gate_action(legacy), "remove")
  # gate-only and ungated allocations accept either action
  expect_identical(random_variance_allocation(
    "gate", terms = "study", sd = prior("gamma", list(2, 2)),
    inclusion = inclusion, gate_action = "redistribute"
  )$gate_action, "redistribute")
  expect_identical(random_variance_allocation(
    "total", terms = c("study", "drug"), sd = prior("gamma", list(2, 2)),
    gate_action = "redistribute"
  )$gate_action, "redistribute")
})

test_that("redistributing allocations emit one active-weight node and guarded factors", {

  redistribute <- .ga_one_level("redistribute")
  syntax <- strsplit(redistribute$formula_syntax, "\n", fixed = TRUE)[[1L]]
  prefix <- "mu__xRE_ALLOCx_total__"
  gate <- function(component) paste0(prefix, "include_", component, "_indicator")
  weight <- function(j) paste0(prefix, "weight[", j, "]")
  active <- paste0(prefix, "active_weight")
  expect_identical(
    sum(syntax == paste0(active, " <- ", gate("study"), " * ", weight(1), " + ",
                         gate("drug"), " * ", weight(2))),
    1L
  )
  factor <- function(component, j){
    paste0(gate(component), " * sqrt(", weight(j), " / max(", weight(j), ", ",
           active, " + step(-", active, ")))")
  }
  expect_true(paste0("mu__xREx__study_intercept = ", prefix, "allocation_sd * ",
                     factor("study", 1)) %in% syntax)
  expect_true(paste0("mu__xREx__drug_intercept = ", prefix, "allocation_sd * ",
                     factor("drug", 2)) %in% syntax)
  # the bound records carry the action, the factors the gates of every
  # component in weight-index order
  design <- redistribute$formula_design
  expect_identical(design$random_allocations$total$gate_action, "redistribute")
  study_binding <- design$random_effects[[1L]]$sd_binding
  expect_identical(study_binding$allocations[[1L]]$gate_action, "redistribute")
  expect_identical(study_binding$factors[[1L]]$peer_inclusion_names,
                   c(gate("study"), gate("drug")))
  expect_identical(study_binding$factors[[1L]]$active_weight_name, active)
  expect_identical(study_binding$factors[[1L]]$allocation, "total")

  # a compulsory component contributes its weight; the order of the inclusion
  # list does not change the weight-index order
  compulsory <- .ga_one_level("redistribute", list(drug = prior("spike", list(.7))))
  expect_true(paste0(active, " <- ", weight(1), " + ", gate("drug"), " * ", weight(2)) %in%
                strsplit(compulsory$formula_syntax, "\n", fixed = TRUE)[[1L]])
  expect_true(paste0("mu__xREx__study_intercept = ", prefix, "allocation_sd * sqrt(", weight(1),
                     " / max(", weight(1), ", ", active, " + step(-", active, ")))") %in%
                strsplit(compulsory$formula_syntax, "\n", fixed = TRUE)[[1L]])
  reversed <- .ga_one_level("redistribute", list(drug = prior("spike", list(.7)),
                                                 study = prior("spike", list(.3))))
  expect_identical(reversed$formula_design$random_effects[[1L]]$sd_binding$factors,
                   study_binding$factors)

  # removal, an omitted action and a stored declaration without the field emit
  # today's syntax: the gate times the square root of the raw weight
  remove <- .ga_one_level("remove")
  omitted <- .ga_formula(prior_random(allocation = random_variance_allocation(
    name = "total", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
    weights = prior("dirichlet", list(alpha = c(2, 3))),
    inclusion = list(study = prior("spike", list(.3)), drug = prior("spike", list(.7)))
  )))
  legacy <- .ga_one_level(NULL)
  expect_identical(omitted$formula_syntax, remove$formula_syntax)
  expect_identical(legacy$formula_syntax, remove$formula_syntax)
  expect_false(grepl("active_weight", remove$formula_syntax, fixed = TRUE))
  expect_true(paste0("mu__xREx__study_intercept = ", prefix, "allocation_sd * ", gate("study"),
                     " * sqrt(", weight(1), ")") %in%
                strsplit(remove$formula_syntax, "\n", fixed = TRUE)[[1L]])
  removal_factor <- remove$formula_design$random_effects[[1L]]$sd_binding$factors[[1L]]
  expect_identical(names(removal_factor),
                   c("weight_name", "index", "scale", "n_targets", "inclusion_name"))
  expect_identical(legacy$formula_design$random_effects[[1L]]$sd_binding$factors,
                   remove$formula_design$random_effects[[1L]]$sd_binding$factors)

  # without gates, and for a gate-only allocation, the actions coincide
  for(case in list(
    function(action) random_variance_allocation(
      name = "total", terms = c(study = "study", drug = "drug"),
      sd = prior("gamma", list(2, 2)), gate_action = action),
    function(action) random_variance_allocation(
      name = "total", terms = c(study = "study"), sd = prior("gamma", list(2, 2)),
      inclusion = list(study = prior("spike", list(.4))), gate_action = action)
  )){
    compile <- function(action){
      .ga_formula(prior_random(sd = prior("gamma", list(2, 2)), allocation = case(action)))$formula_syntax
    }
    expect_identical(compile("redistribute"), compile("remove"))
  }
})

test_that("factor records validate the gates of a redistributing factor", {

  factor <- BayesTools:::.bt_random_variance_allocation_factor(
    weight_name = "w", index = 2L, scale = "total_variance", n_targets = 3L,
    inclusion_name = "g2", peer_inclusion_names = c("g1", "g2", NA),
    active_weight_name = "s", allocation = "total"
  )
  expect_silent(BayesTools:::.bt_check_random_variance_allocation_factor(factor))
  expect_identical(BayesTools:::.bt_random_variance_allocation_factor_gate_names(factor),
                   c("g2", "g1"))
  wrong_own <- factor
  wrong_own$peer_inclusion_names <- c("g1", NA, "g2")
  expect_error(BayesTools:::.bt_check_random_variance_allocation_factor(wrong_own),
               "must list the factor's own inclusion gate at its weight index", fixed = TRUE)
  short <- factor
  short$peer_inclusion_names <- c("g1", "g2")
  expect_error(BayesTools:::.bt_check_random_variance_allocation_factor(short),
               "Redistributing random-effect allocation factor metadata are malformed.",
               fixed = TRUE)
  partial <- factor
  partial$active_weight_name <- NULL
  expect_error(BayesTools:::.bt_check_random_variance_allocation_factor(partial),
               "malformed", fixed = TRUE)
  # the owning allocation of every factor, recorded or from the declared
  # weights and gates
  redistribute <- .ga_one_level("redistribute")
  remove <- .ga_one_level("remove")
  for(result in list(redistribute, remove)){
    design <- result$formula_design
    expect_identical(BayesTools:::.bt_random_variance_allocation_factor_owner(
      design$random_effects[[2L]]$sd_binding$factors[[1L]], design$random_allocations
    ), "total")
  }
  gate_only <- .ga_formula(prior_random(allocation = random_variance_allocation(
    name = "gate", terms = c(study = "study"), sd = prior("gamma", list(2, 2)),
    inclusion = list(study = prior("spike", list(.4))))), "study")$formula_design
  expect_identical(BayesTools:::.bt_random_variance_allocation_factor_owner(
    gate_only$random_effects[[1L]]$sd_binding$factors[[1L]], gate_only$random_allocations
  ), "gate")
})

test_that("one level: component SDs, totals and shares under both actions", {

  gates <- cbind(study = c(1, 1, 0, 0), drug = c(1, 0, 1, 0))
  share <- cbind(c(.6, 1, 0, NA), c(.4, 0, 1, NA))
  reference <- list(
    remove       = list(component = rbind(c(6, 4), c(6, 0), c(0, 4), c(0, 0)),
                        total = c(10, 6, 4, 0)),
    redistribute = list(component = rbind(c(6, 4), c(10, 0), c(0, 10), c(0, 0)),
                        total = c(10, 10, 10, 0))
  )
  for(action in names(reference)){
    fit <- .ga_fit(.ga_one_level(action), .ga_draws(gates))
    .ga_expect_one_level(fit, reference[[action]]$component, reference[[action]]$total,
                         share, info = action)

    # the inclusion list in reversed order
    reversed <- .ga_fit(.ga_one_level(action, list(drug = prior("spike", list(.7)),
                                                   study = prior("spike", list(.3)))),
                        .ga_draws(gates))
    .ga_expect_one_level(reversed, reference[[action]]$component, reference[[action]]$total,
                         share, info = paste(action, "reversed"))

    # zero incoming SD: every contribution is 0, the shares stay the relative
    # gated weights
    zero <- .ga_fit(.ga_one_level(action), .ga_draws(gates, source = 0))
    .ga_expect_one_level(zero, 0 * reference[[action]]$component, rep(0, 4), share,
                         info = paste(action, "zero source"))
  }

  # a compulsory component: only the study gate
  compulsory_gates <- cbind(study = c(1, 0))
  compulsory_share <- cbind(c(.6, 0), c(.4, 1))
  compulsory <- list(
    remove       = list(component = rbind(c(6, 4), c(0, 4)), total = c(10, 4)),
    redistribute = list(component = rbind(c(6, 4), c(0, 10)), total = c(10, 10))
  )
  for(action in names(compulsory)){
    fit <- .ga_fit(.ga_one_level(action, list(study = prior("spike", list(.3)))),
                   .ga_draws(compulsory_gates))
    .ga_expect_one_level(fit, compulsory[[action]]$component, compulsory[[action]]$total,
                         compulsory_share, info = paste(action, "compulsory"))
  }
})

.ga_nested <- function(root_action, child_action){
  .ga_formula(prior_random(
    root = random_variance_allocation(
      name = "root", terms = c(nested = "nested", drug = "drug"),
      sd = prior("gamma", list(2, 2)),
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(nested = prior("spike", list(.6)), drug = prior("spike", list(.5))),
      gate_action = root_action
    ),
    split = random_variance_allocation(
      name = "split", terms = c(study = "study", paper = "paper"),
      parent = allocation_ref("root", "nested"),
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(study = prior("spike", list(.3)), paper = prior("spike", list(.6))),
      gate_action = child_action
    )
  ), blocks = c("study", "paper", "drug"))
}

.ga_nested_draws <- function(root_gates, child_gates, n = 1L){
  list(
    "mu__xRE_ALLOCx_root__allocation_sd" = rep(sqrt(10), n),
    "mu__xRE_ALLOCx_root__weight[1]" = rep(.6, n),
    "mu__xRE_ALLOCx_root__weight[2]" = rep(.4, n),
    "mu__xRE_ALLOCx_root__include_nested_indicator" = rep(root_gates[[1L]], n),
    "mu__xRE_ALLOCx_root__include_drug_indicator" = rep(root_gates[[2L]], n),
    "mu__xRE_ALLOCx_split__weight[1]" = rep(.25, n),
    "mu__xRE_ALLOCx_split__weight[2]" = rep(.75, n),
    "mu__xRE_ALLOCx_split__include_study_indicator" = rep(child_gates[[1L]], n),
    "mu__xRE_ALLOCx_split__include_paper_indicator" = rep(child_gates[[2L]], n)
  )
}

test_that("each nested level acts on the SD its parent passed down", {

  # only the 0.6 root component and its 0.25 child are open, root variance 10
  leaf <- c(remove.remove = 1.5, remove.redistribute = 6,
            redistribute.remove = 2.5, redistribute.redistribute = 10)
  root_total <- c(remove = 6, redistribute = 10)
  for(root_action in c("remove", "redistribute")){
    for(child_action in c("remove", "redistribute")){
      info <- paste(root_action, child_action, sep = ".")
      result <- .ga_nested(root_action, child_action)
      fit <- .ga_fit(result, .ga_nested_draws(c(1, 0), c(1, 0)))
      expect_lt(abs(.ga_values(fit, "(mu) study: var(intercept)") - leaf[[info]]), 1e-12,
                label = info)
      expect_identical(.ga_values(fit, "(mu) paper: var(intercept)"), 0, label = info)
      expect_identical(.ga_values(fit, "(mu) drug: var(intercept)"), 0, label = info)
      draws <- as.matrix(fit$mcmc[[1L]])
      expect_lt(abs(JAGS_evaluate_deterministic(fit, draws, nodes = "mu__xREx__study_intercept")[1L, 1L]^2 -
                      leaf[[info]]), 1e-12, label = info)
      # the local totals: the root passes down its retained variance; the
      # child's total is what it passes to its own children
      expect_lt(abs(.ga_values(fit, "(mu) root: var_total") - root_total[[root_action]]), 1e-12,
                label = info)
      # with only one child open both actions pass it all the child retains
      expect_lt(abs(.ga_values(fit, "(mu) split: var_total") - leaf[[info]]), 1e-12, label = info)

      # every child closed under an open parent: the parent's local total
      # keeps the variance it passed down while the leaves sum to 0
      closed <- .ga_fit(result, .ga_nested_draws(c(1, 0), c(0, 0)))
      expect_lt(abs(.ga_values(closed, "(mu) root: var_total") - root_total[[root_action]]), 1e-12,
                label = info)
      expect_identical(.ga_values(closed, "(mu) split: var_total"), 0, label = info)
      expect_identical(.ga_values(closed, "(mu) study: var(intercept)") +
                         .ga_values(closed, "(mu) paper: var(intercept)"), 0, label = info)
      expect_true(is.na(.ga_values(closed, "(mu) split: var_prop(study)")), label = info)

      # a closed ancestor: zero contributions and undefined shares below it
      ancestor <- .ga_fit(result, .ga_nested_draws(c(0, 1), c(1, 1)))
      expect_identical(.ga_values(ancestor, "(mu) study: var(intercept)"), 0, label = info)
      expect_identical(.ga_values(ancestor, "(mu) split: var_total"), 0, label = info)
      expect_true(is.na(.ga_values(ancestor, "(mu) split: var_prop(study)")), label = info)
      expect_lt(abs(.ga_values(ancestor, "(mu) drug: var(intercept)") -
                      if(identical(root_action, "remove")) 4 else 10), 1e-12, label = info)
    }
  }
})

# The prior law of the study SD multiplier of the one-level fixture,
# Dirichlet(2, 3) and p = (0.3, 0.7), by direct enumeration of the gates:
# 0 (study off), 1 (study alone), sqrt(Beta(2, 3)) (both open).
.ga_masses <- c(zero = .7, one = .3 * .3, share = .3 * .7)

test_that("redistributed SDs, totals and shares have the enumerated prior measure", {

  region <- function(density, lower, upper){
    as.numeric(BayesTools:::.prior_linear_density_region_probability(density, list(
      intervals = matrix(c(lower, upper), 1L),
      indicator = function(x) x > lower & x <= upper
    )))
  }
  points_of <- function(density){
    density$points[density$points$p > 0, , drop = FALSE]
  }
  fit <- .ga_fit(.ga_one_level("redistribute", sd = prior("point", list(2))),
                 .ga_draws(cbind(study = 1, drug = 1), source = 2))
  sd <- parameter_prior_density(fit, .ga_selection(fit, "(mu) study: sd(intercept)"))
  expect_identical(points_of(sd)$x, c(0, 2))
  expect_lt(.ga_max_abs(points_of(sd)$p, .ga_masses[c("zero", "one")]), 1e-14)
  # P(0 < SD <= y) = 0.21 P(Beta(2, 3) <= (y / 2)^2) inside (0, 2)
  y <- c(.4, 1, 1.6)
  expect_lt(max(abs(vapply(y, function(value) region(sd, 0, value), numeric(1)) -
                      .ga_masses[["share"]] * stats::pbeta((y / 2)^2, 2, 3))), 1e-6)
  expect_true(prior_density_ordinate(sd, 1)$exact)
  expect_lt(abs(exp(prior_density_ordinate(sd, 1)$log_density) -
                  .ga_masses[["share"]] * stats::dbeta(.25, 2, 3) * 2 * .5 / 2), 1e-8)
  variance <- parameter_prior_density(fit, .ga_selection(fit, "(mu) study: var(intercept)"))
  expect_identical(points_of(variance)$x, c(0, 4))
  expect_lt(.ga_max_abs(points_of(variance)$p, .ga_masses[c("zero", "one")]), 1e-14)
  # the defined share: masses 0.49 / 0.79 at 0, 0.09 / 0.79 at 1
  share <- parameter_prior_density(fit, .ga_selection(fit, "(mu) total: var_prop(study)"))
  expect_lt(.ga_max_abs(points_of(share)$p, c(.49, .09) / .79), 1e-14)
  expect_lt(abs(region(share, .2, .7) - .21 / .79 * diff(stats::pbeta(c(.2, .7), 2, 3))), 1e-6)
  # the total: 0.21 at 0 and 0.79 at the incoming SD
  total <- parameter_prior_density(fit, .ga_selection(fit, "(mu) total: sd_total"))
  expect_identical(points_of(total)$x, c(0, 2))
  expect_lt(.ga_max_abs(points_of(total)$p, c(.21, .79)), 1e-14)
  # the supports list the atoms of the same measure
  expect_identical(.ga_selection(fit, "(mu) study: sd(intercept)")$quantities$support[[1L]]$points,
                   c(0, 2))
  expect_identical(.ga_selection(fit, "(mu) total: sd_total")$quantities$support[[1L]]$points,
                   c(0, 2))

  # removal of the same allocation: zero 0.7, the full-simplex share 0.3
  removal <- .ga_fit(.ga_one_level("remove", sd = prior("point", list(2))),
                     .ga_draws(cbind(study = 1, drug = 1), source = 2))
  removal_sd <- parameter_prior_density(removal, .ga_selection(removal, "(mu) study: sd(intercept)"))
  expect_lt(.ga_max_abs(points_of(removal_sd)$p, .7), 1e-14)
  # the gate marginals do not depend on the action
  for(component in c("study", "drug")){
    name <- paste0("(mu) total: inclusion(", component, ")")
    expect_identical(parameter_prior_density(fit, .ga_selection(fit, name))$points,
                     parameter_prior_density(removal, .ga_selection(removal, name))$points)
  }

  # a continuous source: the SD has the gamma density on the sole-survivor
  # term and the scale-share product on both-open draws (quadrature)
  continuous <- .ga_fit(.ga_one_level("redistribute"), .ga_draws(cbind(study = 1, drug = 1)))
  density <- parameter_prior_density(continuous, .ga_selection(continuous, "(mu) study: sd(intercept)"))
  expect_lt(.ga_max_abs(points_of(density)$p, .7), 1e-14)
  for(value in c(.3, 1.2)){
    product <- stats::integrate(function(v){
      stats::dbeta(v, 2, 3) * stats::dgamma(value / sqrt(v), 2, 2) / sqrt(v)
    }, 0, 1, rel.tol = 1e-10)$value
    exact <- .ga_masses[["one"]] * stats::dgamma(value, 2, 2) + .ga_masses[["share"]] * product
    ordinate <- prior_density_ordinate(density, value)
    expect_true(ordinate$exact)
    expect_lt(abs(exp(ordinate$log_density) / exact - 1), 1e-5)
  }

  # a source mixture with a zero and a positive point
  mixture <- prior_mixture(list(prior("point", list(0)), prior("point", list(2))),
                           is_null = c(TRUE, FALSE))
  mixed <- .ga_fit(.ga_one_level("redistribute", sd = mixture),
                   .ga_draws(cbind(study = 1, drug = 1), source = 2))
  mixed_sd <- parameter_prior_density(mixed, .ga_selection(mixed, "(mu) study: sd(intercept)"))
  expect_identical(points_of(mixed_sd)$x, c(0, 2))
  expect_lt(.ga_max_abs(points_of(mixed_sd)$p, c(.5 + .5 * .7, .5 * .09)), 1e-14)
})

test_that("a two-share nested path keeps exact atoms and a plotting-only density", {

  fit <- .ga_fit(.ga_nested("redistribute", "redistribute"),
                 .ga_nested_draws(c(1, 1), c(1, 1)))
  selection <- .ga_selection(fit, "(mu) study: sd(intercept)")
  density <- parameter_prior_density(fit, selection)
  expect_null(attr(density, "adaptive_evaluation"))
  expect_false(prior_density_has_provenance(density))
  expect_false(prior_density_ordinate(density, .5)$exact)
  expect_identical(prior_ordinate_status(density, .5)$condition, "BayesTools_inexact_ordinate")
  expect_match(attr(density, "provenance_unavailable"),
               "SD component of a nested variance allocation", fixed = TRUE)
  # the atom at zero: the root's nested gate or the child's study gate off
  zero <- 1 - .6 * .3
  expect_lt(abs(density$points$p[density$points$x == 0] - zero), 1e-14)
  expect_identical(selection$quantities$support[[1L]]$points, 0)
  # a point source: both levels sole survivors pass it whole
  point_fit <- .ga_fit(.ga_formula(prior_random(
    root = random_variance_allocation(
      name = "root", terms = c(nested = "nested", drug = "drug"), sd = prior("point", list(2)),
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(nested = prior("spike", list(.6)), drug = prior("spike", list(.5))),
      gate_action = "redistribute"),
    split = random_variance_allocation(
      name = "split", terms = c(study = "study", paper = "paper"),
      parent = allocation_ref("root", "nested"),
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(study = prior("spike", list(.3)), paper = prior("spike", list(.6))),
      gate_action = "redistribute")
  ), blocks = c("study", "paper", "drug")), .ga_nested_draws(c(1, 1), c(1, 1)))
  point_support <- .ga_selection(point_fit, "(mu) study: sd(intercept)")$quantities$support[[1L]]
  expect_identical(point_support$points, c(0, 2))
})

test_that("R-side prior draws follow the redistributed measure", {

  result <- .ga_one_level("redistribute", sd = prior("point", list(2)))
  allocation <- result$formula_design$random_allocations$total
  columns <- c(
    "mu_intercept", allocation$source_node,
    paste0(allocation$weight_name, "[", 1:2, "]"),
    paste0(.JAGS_prior_dirichlet_eta_name(allocation$weight_name), "[", 1:2, "]"),
    vapply(allocation$inclusion, `[[`, character(1), "prob_name"),
    vapply(allocation$inclusion, `[[`, character(1), "indicator_name"),
    "mu__xREx__study_intercept", "mu__xREx__drug_intercept"
  )
  fit <- .prior_monitor_test_fit(result, columns)
  n <- 20000L
  samples <- transform_prior_samples(fit, n_samples = n, seed = 3071L)
  sd <- as.numeric(as.matrix(parameter_draws(fit, .ga_selection(fit, "(mu) study: sd(intercept)"),
                                             model_samples = samples)))
  expect_identical(sd, unname(samples[, "mu__xREx__study_intercept"]))
  # 5 binomial standard errors (a false alarm below 6e-7 per check)
  bound <- function(p) 5 * sqrt(p * (1 - p) / n)
  expect_lt(abs(mean(sd == 0) - .7), bound(.7))
  expect_lt(abs(mean(sd == 2) - .09), bound(.09))
  for(y in c(.6, 1.2, 1.8)){
    p <- .7 + .21 * stats::pbeta((y / 2)^2, 2, 3)
    expect_lt(abs(mean(sd <= y) - p), bound(p))
  }
  total <- as.numeric(as.matrix(parameter_draws(fit, .ga_selection(fit, "(mu) total: sd_total"),
                                                model_samples = samples)))
  expect_lt(abs(mean(total == 2) - .79), bound(.79))
  expect_true(all(total %in% c(0, 2)))
})

test_that("gate states classify sole survivors from the structure, not from values", {

  gates <- cbind(study = c(1, 1, 0, 1), drug = c(1, 0, 1, 0))
  states_of <- function(fit, name){
    parameter_gate_states(fit, .ga_selection(fit, name))
  }
  # a point source passed whole by a sole survivor is an atom of the SD
  point <- .ga_fit(.ga_one_level("redistribute", sd = prior("point", list(2))),
                   .ga_draws(gates, source = 2))
  expect_identical(states_of(point, "(mu) study: sd(intercept)")$atom, c(NA, 2, 0, 2))
  expect_identical(states_of(point, "(mu) study: var(intercept)")$atom, c(NA, 4, 0, 4))
  expect_identical(states_of(point, "(mu) total: sd_total")$atom, c(2, 2, 2, 2))
  # a continuous source draw of exactly 2 on the same rows stays continuous
  continuous <- .ga_fit(.ga_one_level("redistribute"), .ga_draws(gates, source = 2))
  expect_identical(.ga_values(continuous, "(mu) study: sd(intercept)"), c(2 * sqrt(.6), 2, 0, 2))
  expect_identical(states_of(continuous, "(mu) study: sd(intercept)")$atom, c(NA, NA, 0, NA))
  # under removal a weight draw of exactly 1 with both gates open is a
  # continuous share of the point source, not the atom
  removal <- .ga_fit(.ga_one_level("remove", sd = prior("point", list(2))),
                     .ga_draws(gates, source = 2, weights = c(1, 0)))
  expect_identical(.ga_values(removal, "(mu) study: sd(intercept)"), c(2, 2, 0, 2))
  expect_identical(states_of(removal, "(mu) study: sd(intercept)")$atom, c(NA, NA, 0, NA))

  # an open zero-weight component next to a closed positive-weight one: no
  # active weight, so the SD is 0 and the share is undefined in values and
  # states alike
  zero_weight <- cbind(study = 1, drug = 0)
  for(action in c("remove", "redistribute")){
    fit <- .ga_fit(.ga_one_level(action, sd = prior("point", list(2))),
                   .ga_draws(zero_weight, source = 2, weights = c(0, 1)))
    expect_identical(.ga_values(fit, "(mu) study: sd(intercept)"), 0, label = action)
    expect_true(is.na(.ga_values(fit, "(mu) total: var_prop(study)")), label = action)
    share_states <- states_of(fit, "(mu) total: var_prop(study)")
    expect_false(share_states$defined, label = action)
    expect_true(is.na(share_states$atom), label = action)
    expect_identical(.ga_values(fit, "(mu) total: sd_total"), 0, label = action)
  }
  redistributed <- .ga_fit(.ga_one_level("redistribute", sd = prior("point", list(2))),
                           .ga_draws(zero_weight, source = 2, weights = c(0, 1)))
  expect_identical(states_of(redistributed, "(mu) study: sd(intercept)")$atom, 0)
  expect_identical(states_of(redistributed, "(mu) total: sd_total")$atom, 0)
})

test_that("conditional posteriors of redistributed quantities keep sole-survivor atoms", {

  gates <- cbind(study = c(1, 1, 1, 0, 0), drug = c(1, 0, 0, 1, 0))
  fit <- .ga_fit(.ga_one_level("redistribute", sd = prior("point", list(2))),
                 .ga_draws(gates, source = 2))
  component <- parameter_mixed_posterior(fit, .ga_selection(fit, "(mu) study: sd(intercept)"),
                                         conditional = TRUE)
  expect_identical(as.numeric(component), c(2 * sqrt(.6), 2, 2))
  atoms <- posterior_metadata(component, "atoms")
  expect_identical(as.numeric(atoms$locations), 2)
  expect_lt(abs(atoms$mass - 2 / 3), 1e-14)
  # within the event the prior keeps the sole-survivor atom, P(drug off) = 0.3
  prior <- posterior_metadata(component, "prior_density")
  expect_lt(.ga_max_abs(prior$points$p[prior$points$p > 0], .3), 1e-14)
  expect_identical(posterior_metadata(component, "support")$points, 2)

  # the total within its event (some component open) is the incoming SD
  total <- parameter_mixed_posterior(fit, .ga_selection(fit, "(mu) total: sd_total"),
                                     conditional = TRUE)
  expect_identical(as.numeric(total), rep(2, 4))
  total_prior <- posterior_metadata(total, "prior_density")
  expect_identical(total_prior$points$x[total_prior$points$p > 0], 2)
  expect_lt(abs(sum(total_prior$points$p) - 1), 1e-14)

  # an inclusion event of prior probability zero is diagnosed
  never <- .ga_fit(.ga_one_level("redistribute", list(study = prior("spike", list(0)),
                                                      drug = prior("spike", list(.7)))),
                   .ga_draws(gates))
  expect_error(
    parameter_mixed_posterior(never, .ga_selection(never, "(mu) study: sd(intercept)"),
                              conditional = TRUE),
    class = "BayesTools_inclusion_event_unavailable"
  )
})

test_that("records without the gate action replay as removal", {

  gates <- cbind(study = c(1, 1, 0, 0), drug = c(1, 0, 1, 0))
  remove <- .ga_one_level("remove", sd = prior("point", list(2)))
  legacy <- remove
  strip <- function(x){
    if(!is.list(x)) return(x)
    out <- lapply(x, strip)
    attributes(out) <- attributes(x)
    out$gate_action <- NULL
    out
  }
  legacy$formula_design$random_allocations <- strip(legacy$formula_design$random_allocations)
  legacy$formula_design$random_effects <- lapply(legacy$formula_design$random_effects, function(term){
    term$sd_binding$allocations <- strip(term$sd_binding$allocations)
    term
  })
  expect_null(legacy$formula_design$random_allocations$total$gate_action)
  expect_null(legacy$formula_design$random_effects[[1L]]$sd_binding$allocations[[1L]]$gate_action)
  fits <- lapply(list(remove = remove, legacy = legacy), .ga_fit, draws = .ga_draws(gates, source = 2))
  for(name in c("(mu) study: sd(intercept)", "(mu) total: sd_total", "(mu) total: var_prop(study)")){
    expect_identical(.ga_values(fits$legacy, name), .ga_values(fits$remove, name), label = name)
    expect_identical(.ga_selection(fits$legacy, name)$quantities$support,
                     .ga_selection(fits$remove, name)$quantities$support, label = name)
    expect_identical(parameter_gate_states(fits$legacy, .ga_selection(fits$legacy, name))$atom,
                     parameter_gate_states(fits$remove, .ga_selection(fits$remove, name))$atom,
                     label = name)
  }
  expect_lt(.ga_max_abs(.ga_values(fits$legacy, "(mu) total: var_total"), c(4, 2.4, 1.6, 0)), 1e-12)
})

test_that("a missing gate of another component stops like a missing own gate", {

  fit <- .ga_fit(.ga_one_level("redistribute"), .ga_draws(cbind(study = c(1, 0), drug = c(1, 1))))
  draws <- as.matrix(fit$mcmc[[1L]])
  peer <- "mu__xRE_ALLOCx_total__include_drug_indicator"
  own <- "mu__xRE_ALLOCx_total__include_study_indicator"
  message <- function(gate){
    paste0("Random-effect allocation inclusion samples are missing Bernoulli indicator '", gate, "'.")
  }
  evaluate <- JAGS_deterministic_evaluator(fit, nodes = "mu__xREx__study_intercept")
  peer_error <- expect_error(evaluate(draws[, colnames(draws) != peer]), message(peer), fixed = TRUE)
  own_error <- expect_error(evaluate(draws[, colnames(draws) != own]), message(own), fixed = TRUE)
  expect_identical(class(peer_error), class(own_error))
  expect_error(JAGS_evaluate_deterministic(fit, draws[, colnames(draws) != peer],
                                           nodes = "mu__xREx__study_intercept"),
               message(peer), fixed = TRUE)
  # the catalog lists the peer gate among the SD's dependencies
  expect_true(peer %in% .ga_selection(fit, "(mu) study: sd(intercept)")$quantities$extraction_key[[1L]]$dependencies)

  # the bridge copy of the factors and its evaluator agree with the node
  binding <- attr(fit, "formula_design")$mu$random_effects[[1L]]$sd_binding
  bridge_factors <- lapply(binding$factors, BayesTools:::.bt_JAGS_bridge_allocation_factor_metadata)
  expect_identical(bridge_factors, binding$factors)
  plan <- BayesTools:::.bt_random_effect_compile_allocation_factor_plan(binding$factors)
  expect_identical(plan, binding$factors)
  bridge <- BayesTools:::.bt_JAGS_bridge_compile_allocation_factor_evaluator(
    plan, attr(fit, "prior_list"), posterior_names = colnames(draws)
  )
  expect_identical(
    bridge(draws[, "mu__xRE_ALLOCx_total__allocation_sd"], draws),
    unname(JAGS_evaluate_deterministic(fit, draws, nodes = "mu__xREx__study_intercept")[, 1L])
  )
})

test_that("a redistributing parent of a correlated SD-component child cancels from its correlation", {

  data <- data.frame(study = factor(rep(c("s1", "s2"), each = 4)), x = rep(c(-1, 1), 4),
                     drug = factor(rep(c("a", "b"), 4)))
  result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | study, name = "study") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu", data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation(
        name = "root", terms = c(study = "study", drug = "drug"),
        sd = prior("gamma", list(2, 2)),
        inclusion = list(study = prior("spike", list(.5)), drug = prior("spike", list(.5))),
        gate_action = "redistribute"
      ),
      split = random_variance_allocation(
        name = "split", terms = "study", target = "sd_component",
        parent = allocation_ref("root", "study")
      )
    )
  )
  columns <- c(
    "mu_intercept", "mu__xRE_ALLOCx_root__allocation_sd",
    paste0("mu__xRE_ALLOCx_root__weight[", 1:2, "]"),
    paste0("mu__xRE_ALLOCx_split__weight[", 1:2, "]"),
    "mu__xRE_ALLOCx_root__include_study_indicator", "mu__xRE_ALLOCx_root__include_drug_indicator",
    "mu__xREx__study_xRE_CORx_lkj_u[1]"
  )
  samples <- matrix(.5, 4L, length(columns), dimnames = list(NULL, columns))
  samples[, "mu__xRE_ALLOCx_root__include_study_indicator"] <- c(1, 1, 0, 1)
  samples[, "mu__xRE_ALLOCx_root__include_drug_indicator"] <- c(1, 0, 1, 1)
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), result$prior_list,
                                     formula_design = list(mu = result$formula_design))
  selection <- .ga_selection(fit, "(mu) study: cor(intercept,x)")
  common <- BayesTools:::.bt_parameter_correlation_common_factors(
    BayesTools:::.bt_parameter_point_free_context(fit), selection$quantities
  )
  expect_setequal(common, c("mu__xRE_ALLOCx_root__allocation_sd",
                            "mu__xRE_ALLOCx_root__include_study_indicator",
                            "mu__xRE_ALLOCx_root__include_drug_indicator"))
  expect_true(BayesTools:::.bt_parameter_point_free(fit, selection$quantities))
})

test_that("zero is a product boundary of a redistributed SD unless its path is a certified identity", {

  identity_of <- function(drug_probability, action = "redistribute"){
    fit <- .ga_fit(.ga_one_level(action, list(study = prior("spike", list(.3)),
                                              drug = prior("spike", list(drug_probability)))),
                   .ga_draws(cbind(study = 1, drug = 1)))
    key <- .ga_selection(fit, "(mu) study: sd(intercept)")$quantities$extraction_key[[1L]]
    BayesTools:::.bt_parameter_prior_density_component_identity(fit, key)
  }
  # the other component never opens: the SD is its source times its gate
  expect_true(identity_of(0))
  # otherwise the open components share the incoming SD
  expect_false(identity_of(.7))
  expect_false(identity_of(0, action = "remove"))
})

test_that("redistributing gates keep the gated-allocation refusals", {

  result <- .ga_one_level("redistribute")
  fit <- .ga_fit(result, .ga_draws(cbind(study = c(1, 0), drug = c(1, 1))))
  for(name in c("(mu) total: sd_total", "(mu) study: sd(intercept)")){
    plan <- random_effects_marginal_update_plan(fit, .ga_selection(fit, name))
    expect_identical(plan$family, "unsupported", label = name)
  }
  expect_identical(random_effects_marginal_update_plan(fit, .ga_selection(fit, "(mu) total: sd_total"))$reason,
                   "gated_realized_allocation")
  eligibility <- BayesTools:::.bt_random_effect_centered_eligibility(
    block_prior = random_block(sd = prior("gamma", list(2, 2)), parameterization = "centered"),
    prior_list = result$prior_list,
    sd_binding = result$formula_design$random_effects[[1L]]$sd_binding,
    row_indexed_external_sd = FALSE
  )
  expect_false(eligibility$ok)
  expect_identical(eligibility$reason, "variance-allocation inclusion gate")
  expect_error(
    BayesTools:::.bt_JAGS_bridge_check_no_allocation_inclusion(list(mu = result$formula_design)),
    "Bridge sampling for variance allocation inclusion gates is not implemented",
    fixed = TRUE
  )
})

test_that("printing shows the redistributed component equations and the action", {

  inclusion <- list(study = prior("spike", list(.5)))
  printed <- utils::capture.output(print(random_variance_allocation(
    "total", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
    inclusion = inclusion, gate_action = "redistribute"
  )))
  expect_true(all(c(
    "  sigma_study = sigma_total * I_study * sqrt(w[1] / s)",
    "  sigma_drug = sigma_total * sqrt(w[2] / s)",
    "  s = I_study * w[1] + w[2]",
    "  gate_action: redistribute"
  ) %in% printed))
  resolved <- utils::capture.output(print(random_variance_allocation(
    "total", sd = prior("gamma", list(2, 2)), weights = prior("dirichlet", list(alpha = c(1, 1))),
    inclusion = inclusion, gate_action = "redistribute"
  )))
  expect_true(all(c(
    "  sigma_block[k] = sigma_total * I_k * sqrt(w[k] / s)",
    "  s = sum_k I_k * w[k]"
  ) %in% resolved))
  removal <- utils::capture.output(print(random_variance_allocation(
    "total", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
    inclusion = inclusion
  )))
  expect_true("  sigma_study = sigma_total * I_study * sqrt(w[1])" %in% removal)
  expect_false(any(grepl("gate_action", removal, fixed = TRUE)))
})
