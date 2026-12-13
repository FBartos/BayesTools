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
  # NULL: a stored declaration without the field (before the option)
  allocation$gate_action <- action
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
  draws <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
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

test_that("a multiplier on the total SD scales the component covariances under both actions", {

  # m = 2 on the total SD: the covariance of the model whose total SD draw is
  # m times the declared one, and the declared shares
  gates <- rbind(c(1, 0), c(0, 1), c(1, 1), c(0, 0))
  colnames(gates) <- c("study", "drug")
  multiplied_sd <- prior("gamma", list(2, 2))
  attr(multiplied_sd, "multiply_by") <- 2
  for(action in c("remove", "redistribute")){
    fit <- .ga_fit(.ga_one_level(action, sd = multiplied_sd), .ga_draws(gates))
    declared <- .ga_fit(.ga_one_level(action), .ga_draws(gates))
    reference <- .ga_fit(.ga_one_level(action), .ga_draws(gates, source = 2 * sqrt(10)))
    covariance <- function(object) random_effects_marginal_vcov(object, parameter = "mu")$samples
    expect_lt(.ga_max_abs(covariance(fit), covariance(reference)), 1e-12, label = action)
    expect_gt(.ga_max_abs(covariance(fit), covariance(declared)), 1, label = action)
    for(component in c("study", "drug")){
      name <- paste0("(mu) total: var_prop(", component, ")")
      expect_identical(.ga_values(fit, name), .ga_values(declared, name), label = paste(action, name))
    }
    name <- "(mu) total: sd_total"
    selected <- parameter_catalog_resolve(parameter_catalog(fit, apply_modifiers = FALSE), name)
    expect_identical(as.numeric(as.matrix(parameter_draws(fit, selected))), .ga_values(declared, name), label = action)
    expect_equal(.ga_values(fit, name), 2 * .ga_values(declared, name), label = action)
  }
})

# A root (nested 0.6, drug 0.5; Dirichlet(2, 3)) whose nested component a
# child splits (study 'study_p', paper 0.6; Dirichlet(2, 3)), or, with
# 'gate_only_child', passes to study alone through a gate of probability 0.3.
.ga_nested <- function(root_action, child_action, sd = prior("gamma", list(2, 2)),
                       study_p = .3, gate_only_child = FALSE){
  child <- if(gate_only_child){
    random_variance_allocation(
      name = "split", terms = c(study = "study"), parent = allocation_ref("root", "nested"),
      inclusion = list(study = prior("spike", list(study_p))), gate_action = child_action
    )
  }else{
    random_variance_allocation(
      name = "split", terms = c(study = "study", paper = "paper"),
      parent = allocation_ref("root", "nested"),
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(study = prior("spike", list(study_p)), paper = prior("spike", list(.6))),
      gate_action = child_action
    )
  }
  .ga_formula(prior_random(
    root = random_variance_allocation(
      name = "root", terms = c(nested = "nested", drug = "drug"),
      sd = sd,
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(nested = prior("spike", list(.6)), drug = prior("spike", list(.5))),
      gate_action = root_action
    ),
    split = child
  ), blocks = if(gate_only_child) c("study", "drug") else c("study", "paper", "drug"))
}

# Every configuration of the independent gates 'probability' (named): the 0/1
# 'states' (a data frame, one row per configuration) and their probabilities.
.ga_gate_states <- function(probability){
  states <- expand.grid(rep(list(0:1), length(probability)))
  names(states) <- names(probability)
  list(states = states, weight = apply(as.matrix(states), 1L, function(state){
    prod(ifelse(state == 1, probability, 1 - probability))
  }))
}

.ga_region <- function(density, lower, upper){
  as.numeric(BayesTools:::.prior_linear_density_region_probability(density, list(
    intervals = matrix(c(lower, upper), 1L),
    indicator = function(x) x > lower & x <= upper
  )))
}

.ga_point_mass <- function(density, x){
  sum(density$points$p[density$points$x == x])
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
      draws <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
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
    # an absolute bound: the reference quadrature (relative tolerance 1e-10)
    # of a density below 1 (0.32 and 0.09 here); the two agree to 1e-16
    expect_lt(abs(exp(ordinate$log_density) - exact), 1e-8)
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

test_that("a two-share nested path has exact atoms and an exact density", {

  # the root's nested component (gate 0.6, peer drug 0.5) passes 0 (0.4), the
  # whole SD (0.3) or sqrt(V_1), V_1 ~ Beta(2, 3) (0.3); the child's study
  # component (gate 0.3, peer paper 0.6) 0 (0.7), the whole SD (0.12) or
  # sqrt(V_2), V_2 ~ Beta(2, 3) (0.18): T (0.036), one share (0.09) and the
  # product of two shares (0.054), exact (ordinates within 1e-4 relative of
  # direct integrals, the acceptance of their quadratures)
  fit <- .ga_fit(.ga_nested("redistribute", "redistribute"),
                 .ga_nested_draws(c(1, 1), c(1, 1)))
  selection <- .ga_selection(fit, "(mu) study: sd(intercept)")
  density <- parameter_prior_density(fit, selection)
  expect_identical(attr(density, "adaptive_evaluation")$kind, "allocation_product")
  expect_true(prior_density_has_provenance(density))
  expect_null(attr(density, "provenance_unavailable"))
  weight <- function(t) 2 * exp(3 * log(sin(t)) + 5 * log(cos(t)) - lbeta(2, 3))
  one_share <- function(y){
    stats::integrate(function(t) weight(t) * stats::dgamma(y / sin(t), 2, 2) / sin(t), 0, pi / 2,
                     rel.tol = 1e-12, abs.tol = 0)$value
  }
  two_shares <- function(y){
    stats::integrate(function(t1) vapply(t1, function(t){
      weight(t) * stats::integrate(function(t2){
        m <- sin(t) * sin(t2)
        weight(t2) * stats::dgamma(y / m, 2, 2) / m
      }, 0, pi / 2, rel.tol = 1e-11, abs.tol = 0, subdivisions = 1000L)$value
    }, numeric(1)), 0, pi / 2, rel.tol = 1e-10, abs.tol = 0, subdivisions = 1000L)$value
  }
  for(y in c(.1, .5, 2)){
    ordinate <- prior_density_ordinate(density, y)
    expect_true(ordinate$exact, label = y)
    reference <- .036 * stats::dgamma(y, 2, 2) + .09 * one_share(y) + .054 * two_shares(y)
    expect_lt(abs(ordinate$log_density - log(reference)), 1e-4, label = y)
  }
  expect_identical(prior_ordinate_status(density, .5)$condition, NA_character_)
  # the atom at zero: the root's nested gate or the child's study gate off
  zero <- 1 - .6 * .3
  expect_lt(abs(density$points$p[density$points$x == 0] - zero), 1e-14)
  # the continuous part holds the rest
  expect_lt(abs(.ga_region(density, 0, Inf) - (1 - zero)), 1e-4 * (1 - zero))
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

test_that("an ungated peer is always among the components sharing the redistributed variance", {

  # Dirichlet(1, 2, 3); study and paper gated (0.6, 0.5), drug ungated; a
  # point source 2
  result <- .ga_formula(prior_random(allocation = random_variance_allocation(
    name = "total", terms = c(study = "study", paper = "paper", drug = "drug"),
    sd = prior("point", list(2)), weights = prior("dirichlet", list(alpha = c(1, 2, 3))),
    inclusion = list(study = prior("spike", list(.6)), paper = prior("spike", list(.5))),
    gate_action = "redistribute"
  )), blocks = c("study", "paper", "drug"))
  fit <- .ga_fit(result, list(
    mu_intercept = 0,
    "mu__xRE_ALLOCx_total__include_study_indicator" = 1,
    "mu__xRE_ALLOCx_total__include_paper_indicator" = 1
  ))
  gates <- .ga_gate_states(c(study = .6, paper = .5))
  open_alpha <- as.numeric(as.matrix(gates$states) %*% c(1, 2))
  # the ungated drug passes the source whole when both gated peers are closed
  # (0.2); otherwise its squared multiplier is Beta(3, sum of the open alphas)
  drug <- parameter_prior_density(fit, .ga_selection(fit, "(mu) drug: sd(intercept)"))
  expect_true(prior_density_has_provenance(drug))
  expect_identical(drug$points$x[drug$points$p > 0], 2)
  expect_lt(abs(.ga_point_mass(drug, 2) - sum(gates$weight[open_alpha == 0])), 1e-14)
  for(y in c(.6, 1.2, 1.8)){
    expected <- sum(gates$weight[open_alpha > 0] * stats::pbeta((y / 2)^2, 3, open_alpha[open_alpha > 0]))
    expect_lt(abs(.ga_region(drug, 0, y) - expected), 1e-6, label = paste("drug CDF at", y))
  }
  # a gated component is never the sole survivor next to an ungated one
  study <- parameter_prior_density(fit, .ga_selection(fit, "(mu) study: sd(intercept)"))
  expect_identical(study$points$x[study$points$p > 0], 0)
  expect_lt(abs(.ga_point_mass(study, 0) - .4), 1e-14)
})

test_that("nested terms with at most one share have exact redistributed measures", {

  point <- prior("point", list(2))
  draws <- .ga_nested_draws(c(1, 1), c(1, 1))
  gates <- .ga_gate_states(c(nested = .6, drug = .5, study = .3, paper = .6))
  on <- gates$states == 1
  mass <- function(event) sum(gates$weight[event])
  # the root share of the nested component (drug also open): Beta(2, 3)
  root_share <- function(y) stats::pbeta((y / 2)^2, 2, 3)
  expect_exact <- function(density, atoms, continuous, label){
    expect_true(prior_density_has_provenance(density), label = label)
    expect_identical(density$points$x[density$points$p > 0], as.numeric(names(atoms)), label = label)
    expect_lt(.ga_max_abs(density$points$p[density$points$p > 0], atoms), 1e-14, label = label)
    for(y in c(.4, 1, 1.6)){
      expect_lt(abs(.ga_region(density, 0, y) - continuous(y)), 1e-6, label = paste(label, y))
    }
  }

  # a gate-only child under a redistributing root: the source whole when
  # nested is the sole root survivor and the child's gate is on (0.09)
  gate_only <- .ga_fit(.ga_nested("redistribute", "redistribute", sd = point, gate_only_child = TRUE), draws)
  expect_exact(
    parameter_prior_density(gate_only, .ga_selection(gate_only, "(mu) study: sd(intercept)")),
    atoms = stats::setNames(c(1 - mass(on[, "nested"] & on[, "study"]),
                              mass(on[, "nested"] & !on[, "drug"] & on[, "study"])), c(0, 2)),
    continuous = function(y) mass(on[, "nested"] & on[, "drug"] & on[, "study"]) * root_share(y),
    label = "gate-only child"
  )

  # the child's total passes what its parent component received when some
  # child component is open: the source whole on a sole root survivor (0.216)
  child_open <- on[, "study"] | on[, "paper"]
  redistributed <- .ga_fit(.ga_nested("redistribute", "redistribute", sd = point), draws)
  expect_exact(
    parameter_prior_density(redistributed, .ga_selection(redistributed, "(mu) split: sd_total")),
    atoms = stats::setNames(c(1 - mass(on[, "nested"] & child_open),
                              mass(on[, "nested"] & !on[, "drug"] & child_open)), c(0, 2)),
    continuous = function(y) mass(on[, "nested"] & on[, "drug"] & child_open) * root_share(y),
    label = "redistribute/redistribute split total"
  )
  # under a removing root the parent component is always a share
  removed <- .ga_fit(.ga_nested("remove", "redistribute", sd = point), draws)
  expect_exact(
    parameter_prior_density(removed, .ga_selection(removed, "(mu) split: sd_total")),
    atoms = c("0" = 1 - mass(on[, "nested"] & child_open)),
    continuous = function(y) mass(on[, "nested"] & child_open) * root_share(y),
    label = "remove/redistribute split total"
  )

  # conditional on its own path gates the leaf is the source whole when drug
  # and paper are closed (0.2), and drug when nested is closed (0.4)
  conditional <- function(fit, name){
    BayesTools:::.bt_parameter_prior_density_quantity(
      object = fit, selection = .ga_selection(fit, name),
      n_grid = BayesTools:::.prior_linear_density_default_grid(),
      tail_prob = BayesTools:::.prior_linear_density_tail_prob(), conditional = TRUE
    )
  }
  leaf <- conditional(redistributed, "(mu) study: sd(intercept)")
  expect_identical(leaf$points$x[leaf$points$p > 0], 2)
  event <- on[, "nested"] & on[, "study"]
  expect_lt(abs(.ga_point_mass(leaf, 2) - mass(event & !on[, "drug"] & !on[, "paper"]) / mass(event)), 1e-14)
  drug <- conditional(redistributed, "(mu) drug: sd(intercept)")
  expect_identical(drug$points$x[drug$points$p > 0], 2)
  expect_lt(abs(.ga_point_mass(drug, 2) - mass(on[, "drug"] & !on[, "nested"]) / mass(on[, "drug"])), 1e-14)

  # an ungated leaf is conditioned on its ancestor's gate alone: the source
  # whole when drug (0.5) and paper (0.2) are closed, (1 - 0.5) (1 - 0.2) = 0.4
  ungated_child <- .ga_formula(prior_random(
    root = random_variance_allocation(
      name = "root", terms = c(nested = "nested", drug = "drug"), sd = point,
      weights = prior("dirichlet", list(alpha = c(2, 3))),
      inclusion = list(nested = prior("spike", list(.6)), drug = prior("spike", list(.5))),
      gate_action = "redistribute"
    ),
    split = random_variance_allocation(
      name = "split", terms = c(study = "study", paper = "paper"), parent = allocation_ref("root", "nested"),
      weights = prior("dirichlet", list(alpha = c(2, 3))), inclusion = list(paper = prior("spike", list(.2))),
      gate_action = "redistribute"
    )
  ), blocks = c("study", "paper", "drug"))
  states <- expand.grid(nested = 0:1, drug = 0:1, paper = 0:1)
  ungated_draws <- .ga_nested_draws(c(1, 1), c(1, 1), n = nrow(states))
  for(gate in names(states)){
    prefix <- if(identical(gate, "paper")) "mu__xRE_ALLOCx_split__include_" else "mu__xRE_ALLOCx_root__include_"
    ungated_draws[[paste0(prefix, gate, "_indicator")]] <- states[[gate]]
  }
  ungated <- .ga_fit(ungated_child, ungated_draws)
  leaf <- conditional(ungated, "(mu) study: sd(intercept)")
  expect_identical(leaf$points$x[leaf$points$p > 0], 2)
  expect_lt(abs(.ga_point_mass(leaf, 2) - .4), 1e-14)
  leaf_posterior <- parameter_mixed_posterior(ungated, .ga_selection(ungated, "(mu) study: sd(intercept)"),
                                              conditional = TRUE)
  expect_length(leaf_posterior, sum(states$nested == 1))
})

test_that("an SD-component child of a redistributing parent splits the redistributed SD", {

  data <- data.frame(study = factor(rep(c("s1", "s2", "s3"), each = 4)), x = rep(c(-1, 1), 6),
                     drug = factor(rep(c("a", "b", "c"), 4)))
  result <- JAGS_formula(
    formula = ~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
      random(1 | drug, name = "drug", covariance = "diag"),
    parameter = "mu", data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation(
        name = "root", terms = c(study = "study", drug = "drug"), sd = prior("point", list(2)),
        weights = prior("dirichlet", list(alpha = c(2, 3))),
        inclusion = list(study = prior("spike", list(.6)), drug = prior("spike", list(.5))),
        gate_action = "redistribute"
      ),
      split = random_variance_allocation(
        name = "split", terms = "study", target = "sd_component",
        parent = allocation_ref("root", "study"), weights = prior("dirichlet", list(alpha = c(1, 2)))
      )
    )
  )
  # root gates (study, drug): both open, study alone, study closed; root
  # weights (0.6, 0.4), child weights (0.3, 0.7)
  study_gate <- c(1, 1, 0)
  drug_gate <- c(1, 0, 1)
  samples <- cbind(
    "mu_intercept" = 0, "mu__xRE_ALLOCx_root__allocation_sd" = 2,
    "mu__xRE_ALLOCx_root__weight[1]" = .6, "mu__xRE_ALLOCx_root__weight[2]" = .4,
    "mu__xRE_ALLOCx_root__include_study_indicator" = study_gate,
    "mu__xRE_ALLOCx_root__include_drug_indicator" = drug_gate,
    "mu__xRE_ALLOCx_split__weight[1]" = .3, "mu__xRE_ALLOCx_split__weight[2]" = .7
  )
  fit <- .parameter_catalog_test_fit(coda::mcmc.list(coda::mcmc(samples)), result$prior_list,
                                     formula_design = list(mu = result$formula_design))
  # the root passes the study component 2 sqrt(0.6 / s) when its gate is on,
  # s = 0.6 + 0.4 I_drug; the child splits it by sqrt(w_k)
  incoming <- 2 * study_gate * sqrt(.6 / (.6 * study_gate + .4 * drug_gate))
  for(k in 1:2){
    name <- paste0("(mu) study: sd(", c("intercept", "x")[k], ")")
    expect_lt(.ga_max_abs(.ga_values(fit, name), incoming * sqrt(c(.3, .7)[k])), 1e-14, label = name)
    # the zero atom: the study gate off
    density <- parameter_prior_density(fit, .ga_selection(fit, name))
    expect_identical(density$points$x[density$points$p > 0], 0, label = name)
    expect_lt(abs(.ga_point_mass(density, 0) - .4), 1e-14, label = name)
  }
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
})

test_that("an open component of zero active weight is continuous, not the closed atom", {

  # draw 1: study open with weight exactly 0 and drug closed (s = 0, an event
  # of prior probability zero: the SD and the total are 0 by the law); draw 2:
  # both open; draw 3: study closed; draws 4-5: study the sole survivor; draw
  # 6: both closed
  gates <- cbind(study = c(1, 1, 0, 1, 1, 0), drug = c(0, 1, 1, 0, 0, 0))
  draws <- .ga_draws(gates, source = 2)
  draws[["mu__xRE_ALLOCx_total__weight[1]"]] <- c(0, rep(.6, 5))
  draws[["mu__xRE_ALLOCx_total__weight[2]"]] <- c(1, rep(.4, 5))
  component <- "(mu) study: sd(intercept)"
  total <- "(mu) total: sd_total"
  for(source in c("point", "gamma")){
    point <- identical(source, "point")
    fit <- .ga_fit(.ga_one_level("redistribute", sd = if(point) prior("point", list(2)) else prior("gamma", list(2, 2))),
                   draws)
    expect_identical(.ga_values(fit, component), c(0, 2 * sqrt(.6), 0, 2, 2, 0), label = source)
    expect_identical(.ga_values(fit, total), c(0, 2, 2, 2, 2, 0), label = source)
    # the closed atom is the gates alone
    expect_identical(parameter_gate_states(fit, .ga_selection(fit, component))$atom,
                     if(point) c(NA, NA, 0, 2, 2, 0) else c(NA, NA, 0, NA, NA, 0), label = source)
    expect_identical(parameter_gate_states(fit, .ga_selection(fit, total))$atom,
                     if(point) c(NA, 2, 2, 2, 2, 0) else c(NA, NA, NA, NA, NA, 0), label = source)

    # within the inclusion events the zero-weight draw is on the continuous part
    conditional <- parameter_mixed_posterior(fit, .ga_selection(fit, component), conditional = TRUE)
    expect_identical(as.numeric(conditional), c(0, 2 * sqrt(.6), 2, 2), label = source)
    atoms <- posterior_metadata(conditional, "atoms")
    expect_identical(as.numeric(atoms$locations), if(point) 2 else numeric(), label = source)
    if(point) expect_lt(abs(atoms$mass - .5), 1e-15, label = source)
    conditional_total <- parameter_mixed_posterior(fit, .ga_selection(fit, total), conditional = TRUE)
    expect_identical(as.numeric(conditional_total), c(0, 2, 2, 2, 2), label = source)
    atoms <- posterior_metadata(conditional_total, "atoms")
    expect_identical(as.numeric(atoms$locations), if(point) 2 else numeric(), label = source)
    if(point) expect_lt(abs(atoms$mass - .8), 1e-15, label = source)

    # the unconditional zero atom counts only the closed-gate draws
    zero_mass <- function(name){
      atoms <- posterior_metadata(parameter_mixed_posterior(fit, .ga_selection(fit, name)), "atoms")
      atoms$mass[as.numeric(atoms$locations) == 0]
    }
    expect_lt(abs(zero_mass(component) - 2 / 6), 1e-15, label = source)
    expect_lt(abs(zero_mass(total) - 1 / 6), 1e-15, label = source)
  }
})

test_that("gate states read the weights the draws carry: simplex, Gamma coordinates or none", {

  # draws (study, drug) = (1, 1), (1, 0), (0, 1), (0, 0); positive weights
  # (0.6, 0.4); a point source 2. The states follow from the gates alone:
  # removal shares as the base revision classified them, redistributed SDs
  # 0 when the own gate is closed and the source whole on a sole survivor.
  gates <- cbind(study = c(1, 1, 0, 0), drug = c(1, 0, 1, 0))
  expected <- list(
    remove = list("(mu) total: var_prop(study)" = list(atom = c(NA, 1, 0, NA),
                                                     defined = c(TRUE, TRUE, TRUE, FALSE))),
    redistribute = list("(mu) study: sd(intercept)" = list(atom = c(NA, 2, 0, 0), defined = rep(TRUE, 4)),
                        "(mu) total: sd_total"      = list(atom = c(2, 2, 2, 0), defined = rep(TRUE, 4)))
  )
  for(action in names(expected)){
    result <- .ga_one_level(action, sd = prior("point", list(2)))
    simplex <- .ga_fit(result, .ga_draws(gates, source = 2))
    weight_name <- result$formula_design$random_allocations$total$weight_name
    weights <- paste0(weight_name, "[", 1:2, "]")
    samples <- as.matrix(coda::as.mcmc.list(simplex)[[1L]])
    # the Gamma coordinates of the same weights (any common scale)
    eta <- samples[, weights] * 3
    colnames(eta) <- paste0(BayesTools:::.JAGS_prior_dirichlet_eta_name(weight_name), "[", 1:2, "]")
    gamma <- .parameter_catalog_test_fit(
      coda::mcmc.list(coda::mcmc(cbind(samples[, setdiff(colnames(samples), weights)], eta))),
      result$prior_list, formula_design = list(mu = result$formula_design)
    )
    # a derived-draw view without the weights (the fit monitored them)
    view <- JAGS_with_draws(simplex, coda::mcmc.list(coda::mcmc(
      samples[, setdiff(colnames(samples), weights), drop = FALSE])))
    for(name in names(expected[[action]])){
      states <- lapply(list(simplex = simplex, gamma = gamma, view = view), function(fit){
        parameter_gate_states(fit, .ga_selection(fit, name))
      })
      for(case in names(states)){
        info <- paste(action, name, case)
        expect_identical(states[[case]]$atom, expected[[action]][[name]]$atom, label = info)
        expect_identical(states[[case]]$defined, expected[[action]][[name]]$defined, label = info)
        expect_identical(states[[case]], states$simplex, label = info)
      }
    }
  }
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

})

test_that("inclusion events of prior probability zero are decided gate by gate", {

  zero_class <- c("BayesTools_inclusion_event_unavailable", "BayesTools_no_defined_posterior_draws")
  gates <- cbind(study = c(1, 1, 0), drug = c(1, 0, 1))
  for(action in c("remove", "redistribute")){
    # a gate that never opens: the event of the SD (AND) is impossible, and
    # the refusal keeps the class of an event without posterior draws
    never <- .ga_fit(.ga_one_level(action, list(study = prior("spike", list(0)),
                                                drug = prior("spike", list(.7)))),
                     .ga_draws(gates))
    error <- expect_error(
      parameter_mixed_posterior(never, .ga_selection(never, "(mu) study: sd(intercept)"),
                                conditional = TRUE),
      "The inclusion event of '(mu) study: sd(intercept)' is unavailable: it has prior probability zero.",
      fixed = TRUE
    )
    expect_true(all(zero_class %in% class(error)), label = action)
    # every gate never opens: the event of the total (OR) is impossible
    none <- .ga_fit(.ga_one_level(action, list(study = prior("spike", list(0)),
                                               drug = prior("spike", list(0)))),
                    .ga_draws(gates))
    expect_error(parameter_mixed_posterior(none, .ga_selection(none, "(mu) total: sd_total"),
                                           conditional = TRUE),
                 class = "BayesTools_inclusion_event_unavailable")

    # two path gates of prior probability 1e-200: their conjunction is
    # positive (the product underflows), so draws in it give a result
    tiny <- .ga_formula(prior_random(
      root = random_variance_allocation(
        "root", c(nested = "nested", drug = "drug"), sd = prior("point", list(2)),
        weights = prior("dirichlet", list(c(2, 3))),
        inclusion = list(nested = prior("spike", list(1e-200))), gate_action = action),
      split = random_variance_allocation(
        "split", c(study = "study", paper = "paper"), parent = allocation_ref("root", "nested"),
        weights = prior("dirichlet", list(c(2, 3))),
        inclusion = list(study = prior("spike", list(1e-200))), gate_action = action)
    ), blocks = c("study", "paper", "drug"))
    draws <- .ga_nested_draws(c(1, 1), c(1, 1))
    draws[["mu__xRE_ALLOCx_root__allocation_sd"]] <- 2
    fit <- .ga_fit(tiny, draws)
    conditional <- parameter_mixed_posterior(fit, .ga_selection(fit, "(mu) study: sd(intercept)"),
                                             conditional = TRUE)
    # every component open (drug and paper are ungated): both actions give
    # 2 sqrt(0.6) sqrt(0.25)
    expect_lt(abs(as.numeric(conditional) - 2 * sqrt(.6 * .25)), 1e-14, label = action)

    # a total combining parent and component gates keeps its own refusal, also
    # when a component gate never opens
    mixed <- .ga_fit(.ga_nested(action, action, study_p = 0), .ga_nested_draws(c(1, 0), c(0, 1)))
    error <- expect_error(
      parameter_mixed_posterior(mixed, .ga_selection(mixed, "(mu) split: sd_total"), conditional = TRUE),
      "it combines parent-allocation and component inclusion gates.",
      fixed = TRUE
    )
    expect_false(inherits(error, "BayesTools_inclusion_event_unavailable"), label = action)
  }
})

# A design without the fields the gate action added (as built before the
# option existed): 'gate_action' on any record, and the redistribution fields
# of a factor record (weight_name, index, scale, n_targets, ...).
.ga_strip_gate_action <- function(x){
  if(!is.list(x)) return(x)
  out <- lapply(x, .ga_strip_gate_action)
  attributes(out) <- attributes(x)
  fields <- if(all(c("weight_name", "index", "scale", "n_targets") %in% names(out))){
    BayesTools:::.bt_random_variance_allocation_redistribution_fields
  }else{
    "gate_action"
  }
  out[intersect(names(out), fields)] <- NULL
  out
}

test_that("removal records keep the fields of designs that predate the gate action", {

  # only a redistributing allocation records its action: the bound records
  # and allocation metadata of removal designs (gated, ungated, nested and an
  # SD-component child) equal the same design without the new fields, as the
  # base revision built it
  removal <- list(
    gated   = .ga_one_level("remove", sd = prior("point", list(2))),
    ungated = .ga_formula(prior_random(allocation = random_variance_allocation(
      name = "total", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
      weights = prior("dirichlet", list(alpha = c(2, 3)))))),
    nested  = .ga_nested("remove", "remove"),
    sd_component = JAGS_formula(
      formula = ~ 1 + random(1 + x | study, name = "study", covariance = "diag") +
        random(1 | drug, name = "drug", covariance = "diag"),
      parameter = "mu", data = cbind(.ga_data, x = c(-1, 1, -1, 1)),
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(
        root = random_variance_allocation(
          name = "root", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
          inclusion = list(drug = prior("spike", list(.5)))),
        split = random_variance_allocation(
          name = "split", terms = "study", target = "sd_component",
          parent = allocation_ref("root", "study"))))
  )
  for(case in names(removal)){
    design <- removal[[case]]$formula_design
    expect_identical(.ga_strip_gate_action(design), design, label = case)
    expect_false("gate_action" %in% unlist(lapply(design$random_allocations, names)), label = case)
  }
  # a redistributing design records its action on the bound records
  redistribute <- .ga_one_level("redistribute")$formula_design
  expect_identical(redistribute$random_allocations$total$gate_action, "redistribute")
  expect_identical(redistribute$random_effects[[2L]]$sd_binding$allocations[[1L]]$gate_action, "redistribute")

  # a stored declaration without the field compiles to the same removal design
  # and replays the removal law
  legacy <- .ga_one_level(NULL, sd = prior("point", list(2)))
  expect_identical(legacy$formula_design, removal$gated$formula_design)
  gates <- cbind(study = c(1, 1, 0, 0), drug = c(1, 0, 1, 0))
  fit <- .ga_fit(legacy, .ga_draws(gates, source = 2))
  expect_lt(.ga_max_abs(.ga_values(fit, "(mu) total: var_total"), c(4, 2.4, 1.6, 0)), 1e-12)
  expect_lt(.ga_max_abs(.ga_values(fit, "(mu) study: var(intercept)"), c(2.4, 2.4, 0, 0)), 1e-12)
})

test_that("a missing gate of another component stops like a missing own gate", {

  fit <- .ga_fit(.ga_one_level("redistribute"), .ga_draws(cbind(study = c(1, 0), drug = c(1, 1))))
  draws <- as.matrix(coda::as.mcmc.list(fit)[[1L]])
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

test_that("component atoms are closed forms beyond the free-gate enumeration limit", {

  # 22 components: the first with its own gate probability 'own', 21 free
  # peers of probability 0.5; Dirichlet(1, ..., 22); a point source 2
  k <- 22L
  components <- paste0("g", seq_len(k))
  data <- as.data.frame(stats::setNames(rep(list(factor(c("a", "a", "b", "b"))), k), components))
  build <- function(own){
    result <- JAGS_formula(
      formula = stats::as.formula(paste(
        "~ 1 +", paste0("random(1 | ", components, ", name = '", components, "', covariance = 'diag')",
                        collapse = " + "))),
      parameter = "mu", data = data,
      prior_list = list(intercept = prior("normal", list(0, 1))),
      prior_random = prior_random(random_variance_allocation(
        name = "tot", terms = components, sd = prior("point", list(2)),
        weights = prior("dirichlet", list(alpha = seq_len(k))),
        inclusion = stats::setNames(lapply(c(own, rep(.5, k - 1L)), function(p) prior("spike", list(p))),
                                    components),
        gate_action = "redistribute"
      ))
    )
    allocation <- result$formula_design$random_allocations$tot
    .ga_fit(result, c(
      list(mu_intercept = 0, "mu__xRE_ALLOCx_tot__allocation_sd" = 2),
      stats::setNames(as.list(rep(c(0, 1), c(1L, k - 1L))),
                      vapply(allocation$inclusion, `[[`, character(1), "indicator_name")),
      stats::setNames(as.list(rep(1 / k, k)), paste0(allocation$weight_name, "[", seq_len(k), "]"))
    ))
  }
  name <- "(mu) g1: sd(intercept)"

  # the atoms: 0 with probability 0.7 and the source whole with probability
  # 0.3 * 2^-21 (every peer closed)
  fit <- build(.3)
  selection <- .ga_selection(fit, name)
  expect_identical(selection$quantities$support[[1L]]$points, c(0, 2))
  chain <- BayesTools:::.bt_parameter_prior_density_component_chain(fit, selection$quantities$extraction_key[[1L]])
  law <- BayesTools:::.bt_parameter_prior_density_chain_law(chain$factors, attr(fit, "prior_list"),
                                                            atoms_only = TRUE)
  expect_lt(abs(law$zero - .7), 1e-15)
  identity <- Filter(function(term) length(term$shares) == 0L, law$terms)
  expect_length(identity, 1L)
  expect_lt(abs(identity[[1L]]$weight - .3 * 2^-21), 1e-20)
  # the continuous part would enumerate 2^21 sets: a classed refusal
  error <- expect_error(parameter_prior_density(fit, selection),
                        "unavailable for more than 20 free inclusion gates. It has 21 free inclusion gates.",
                        fixed = TRUE)
  expect_s3_class(error, "BayesTools_formula_measure_unavailable")
  expect_identical(error$reason, "structural_target_law_unavailable")

  # a component that never opens is the point at zero, and its inclusion
  # event is refused
  never <- build(0)
  selection <- .ga_selection(never, name)
  density <- parameter_prior_density(never, selection)
  expect_identical(density$points$x[density$points$p > 0], 0)
  expect_identical(.ga_point_mass(density, 0), 1)
  expect_identical(as.numeric(parameter_mixed_posterior(never, selection)), 0)
  expect_error(parameter_mixed_posterior(never, selection, conditional = TRUE),
               class = "BayesTools_inclusion_event_unavailable")
})

test_that("a gate that never opens anywhere on the path makes the SD the point at zero", {

  # a never-open leaf of a redistributing child whose parent component
  # 'branch' has 21 free peer gates (beyond the enumeration limit); the
  # child's other component is ungated
  peers <- paste0("p", seq_len(21L))
  blocks <- c("leaf", "other", peers)
  data <- as.data.frame(stats::setNames(rep(list(factor(c("a", "a", "b", "b"))), length(blocks)), blocks))
  spikes <- function(p) lapply(p, function(x) prior("spike", list(x)))
  result <- JAGS_formula(
    formula = stats::as.formula(paste(
      "~ 1 +", paste0("random(1 | ", blocks, ", name = '", blocks, "', covariance = 'diag')", collapse = " + "))),
    parameter = "mu", data = data,
    prior_list = list(intercept = prior("normal", list(0, 1))),
    prior_random = prior_random(
      root = random_variance_allocation(
        name = "root", terms = c("branch", peers), sd = prior("point", list(2)),
        inclusion = spikes(stats::setNames(c(.3, rep(.5, 21L)), c("branch", peers))),
        weights = prior("dirichlet", list(alpha = seq_len(22L))), gate_action = "redistribute"
      ),
      child = random_variance_allocation(
        name = "child", terms = c("leaf", "other"), parent = allocation_ref("root", "branch"),
        inclusion = spikes(c(leaf = 0)), weights = prior("dirichlet", list(alpha = c(2, 3))),
        gate_action = "redistribute"
      )
    )
  )
  draws <- list(mu_intercept = c(0, 0), "mu__xRE_ALLOCx_root__allocation_sd" = c(2, 2))
  for(allocation in result$formula_design$random_allocations){
    k <- allocation$n_targets
    draws <- c(draws, stats::setNames(as.list(rep(1 / k, k)), paste0(allocation$weight_name, "[", seq_len(k), "]")))
    for(record in allocation$inclusion){
      draws[[record$indicator_name]] <- if(grepl("include_leaf_", record$indicator_name)) c(0, 0) else c(0, 1)
    }
  }
  fit <- .ga_fit(result, draws)
  selection <- .ga_selection(fit, "(mu) leaf: sd(intercept)")
  expect_identical(.ga_values(fit, "(mu) leaf: sd(intercept)"), c(0, 0))
  density <- parameter_prior_density(fit, selection)
  expect_identical(density$points$x[density$points$p > 0], 0)
  expect_identical(.ga_point_mass(density, 0), 1)
  mixed <- parameter_mixed_posterior(fit, selection)
  expect_identical(as.numeric(mixed), c(0, 0))
  atoms <- posterior_metadata(mixed, "atoms")
  expect_identical(as.numeric(atoms$locations), 0)
  expect_lt(abs(atoms$mass - 1), 1e-15)
  expect_error(parameter_mixed_posterior(fit, selection, conditional = TRUE),
               class = "BayesTools_inclusion_event_unavailable")
})

test_that("nested multiplier laws refuse more than 2^20 combined terms", {

  # two levels of 1025 distinct shares each: 1,050,625 products
  law <- list(zero = .1, terms = lapply(seq_len(1025L), function(i){
    list(weight = .9 / 1025, shares = list(BayesTools:::.prior_allocation_share(1, i, 1, 1)))
  }))
  error <- expect_error(
    BayesTools:::.bt_parameter_prior_density_fold_laws(list(law, law)),
    "1,050,625 multiplier terms, more than the limit of 1,048,576 (2^20)", fixed = TRUE
  )
  expect_s3_class(error, "BayesTools_formula_prior_density_unavailable")
  expect_s3_class(error, "BayesTools_formula_measure_unavailable")
  expect_identical(error$reason, "structural_target_law_unavailable")
  expect_null(BayesTools:::.bt_parameter_prior_density_fold_laws(list(law, law), atoms_only = TRUE))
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
    "  sigma_study = sigma_drug = 0 if s = 0",
    "  gate_action: redistribute"
  ) %in% printed))
  resolved <- utils::capture.output(print(random_variance_allocation(
    "total", sd = prior("gamma", list(2, 2)), weights = prior("dirichlet", list(alpha = c(1, 1))),
    inclusion = inclusion, gate_action = "redistribute"
  )))
  expect_true(all(c(
    "  sigma_block[k] = sigma_total * I_k * sqrt(w[k] / s)",
    "  s = sum_k I_k * w[k]",
    "  sigma_block[k] = 0 if s = 0"
  ) %in% resolved))
  removal <- utils::capture.output(print(random_variance_allocation(
    "total", terms = c(study = "study", drug = "drug"), sd = prior("gamma", list(2, 2)),
    inclusion = inclusion
  )))
  expect_true("  sigma_study = sigma_total * I_study * sqrt(w[1])" %in% removal)
  expect_false(any(grepl("gate_action|if s = 0", removal)))
})
