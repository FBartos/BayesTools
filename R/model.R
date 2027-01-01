# Model compilation is the only place where semantic IDs become JAGS nodes.
# The same binding drives monitor selection, reported draws and gate events.
.model_stop <- function(message, class = "bt_invalid_model") {
  stop(errorCondition(message, class = c(class, "bt_error"), call = NULL))
}

bt_record <- function(type, fields) {
  if (!is.character(type) || length(type) != 1L || is.na(type) || !nzchar(type) ||
      !is.list(fields) || !length(fields) || is.null(names(fields)) ||
      anyNA(names(fields)) || any(!nzchar(names(fields))) || anyDuplicated(names(fields))) {
    .model_stop("Records require a type and distinct named fields.")
  }
  object <- list2env(fields, parent = emptyenv())
  class(object) <- type
  lockEnvironment(object, bindings = TRUE)
  object
}

.valid_ids <- function(x) is.character(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Model with shared inclusion indicators
#'
#' @section Model and estimand of a scalar model:
#' Given data \eqn{y}, let \eqn{G_k} select the alternative or null
#' law for all coordinates of group \eqn{k}. The posterior is
#' \deqn{p(G,\theta\mid y)\propto L(y\mid\theta)\,p(G)\prod_j\pi_{j,G_{k(j)}}(\theta_j).}
#' Here `syntax` supplies the observation model. Ungated groups are always
#' included and points have unit mass at their declared values.
#'
#' @section Derivation:
#' `.compile_model()` binds `priors` and `nulls` to `nodes` in the order
#' of their identifiers, sharing one Bernoulli draw per gated group.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-projection.R` and `tests/testthat/test-maths-regression.R`
#' @noRd
bt_model <- function(syntax, data, priors, nodes = names(priors), groups = names(priors),
                     nulls = list(), derived = character()) {
  .compile_model(syntax, data, priors, nodes, groups, nulls, derived, NULL)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior and observation program
#'
#' Compile the model sampled by `bt_fit()` and the observation equations
#' needed to score physical parameter values.
#'
#' @section Model and estimand of the compiled posterior:
#' Write \eqn{g} for the raw gate pattern and \eqn{u} for the selected
#' prior sources, including auxiliary variables. Let \eqn{h_g(u)} give
#' the model parameters. Conditional on the supplied data and design,
#' the target with respect to gate masses and source measures is
#' \deqn{p(g,u\mid y)\propto p(g)\,\pi_g(u)\,F(y,g,u)\,L(y\mid h_g(u)).}
#' Here \eqn{\pi_g} contains the declared priors, including any joint
#' structured laws. \eqn{F=1} unless `improper` replaces a prior statement.
#' The observation score for replay is \eqn{\log L}, with its constants.
#'
#' @section Derivation:
#' 1. For a scalar group with alternative and null weights \eqn{a,b},
#'    solve \eqn{p/(1-p)=a/b}. Store
#'    \eqn{p=\mathrm{logit}^{-1}(\log a-\log b)} in `mass` once per
#'    group. Set \eqn{p=1} without a null. `.structured_plan()` supplies
#'    the gates and joint sources for structured groups.
#' 2. Draw both proper branches and set
#'    \eqn{\theta_j=g_k u_{j1}+(1-g_k)u_{j0}}. Integrating the unused
#'    branch gives one. `declare` uses `bt_law_jags()` or `.mixture_code()`,
#'    whose component index selects a law within the branch.
#'    `.beta_logit_code()` supplies saved log odds for sparse beta laws.
#'    An alias simply copies its owner.
#' 3. For each joint gate prior, let \eqn{r(g)} be the product of reference
#'    Bernoulli masses and \eqn{p(g)} the desired raw mass on its gates.
#'    Without `stride`, `bt_gate_prior()` leaves the independent reference
#'    unchanged. Otherwise read `ratio` at cell \eqn{1+g^\top\mathrm{stride}}.
#'    Observing `btGateAccepted` equal to one changes the program mass to
#'    \deqn{r(g)\frac{p(g)}{M r(g)}=p(g)/M,\qquad M=\max_g p(g)/r(g).}
#'    The common constant cancels in the posterior. Replay omits this
#'    artificial observation and evidence uses the normalized gate prior.
#' 4. For an ungated improper source \eqn{x}, `prior_jeffreys()` declares
#'    \eqn{k(x)=1} on the line for location, or \eqn{1/x} for scale and
#'    \eqn{\sqrt{\psi_1(x)-1/x}} for gamma shape on \eqn{x>0}, where
#'    \eqn{\psi_1} is trigamma. Replace the JAGS statement by one of
#'    density \eqn{k(x)F_j}. For example `dbtreciprocal(c)` contributes
#'    \eqn{-\log x+\log c} for positive \eqn{c}. Thus
#'    \eqn{F=\prod_j F_j}. The `bt_bridge()` callback must include \eqn{F}
#'    inside any integral over variables on which it depends.
#' 5. Prepend `code` to the supplied model body. When a separate graph is
#'    needed, `replay` or `physical_replay` binds the physical inputs and
#'    reconstructs any centered auxiliaries. The writable normal nodes
#'    contribute no density to the observation score.
#'
#' @section What must not change:
#' A group's reference odds enter once regardless of its dimension.
#' Keep prior factors separate from observed data and preserve the original
#' observation equations when the sampling likelihood uses latent variables.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gate-prior.R`, `tests/testthat/test-jeffreys.R`
#' and `tests/testthat/test-maths-regression.R`
#' @noRd
.compile_model <- function(syntax, data, priors, nodes, groups, nulls, derived, design,
                           scale = NULL, auxiliary = list(), modifiers = list(), component_scales = NULL, aliases = NULL,
                           likelihood_body = NULL, auxiliary_charts = NULL, replay_data = NULL,
                           reduced = NULL, gate_prior = NULL, improper = NULL, budget = NULL) {
  if (!is.character(syntax) || length(syntax) != 1L || is.na(syntax) ||
      !grepl("^\\s*model\\s*\\{", syntax) || !grepl("\\}\\s*$", syntax)) {
    .model_stop("Supply one complete JAGS model block.")
  }
  ids <- names(priors)
  if (!is.list(priors) || !length(priors) || !.valid_ids(ids) ||
      !all(vapply(priors, inherits, logical(1), "bt_law"))) {
    .model_stop("Supply a named prior law per fitted coordinate.")
  }
  if (!is.list(data) || (length(data) && !.valid_ids(names(data))) ||
      !all(vapply(data, function(x) is.numeric(x) && length(x) && all(is.finite(x)), logical(1)))) {
    .model_stop("Supply named, nonempty finite numeric JAGS data.")
  }
  if (!is.character(groups) || length(groups) != length(ids) || anyNA(groups) || any(!nzchar(groups)) ||
      length(nodes) != length(ids) || !.valid_ids(nodes) ||
      !is.character(derived) || (length(derived) && !.valid_ids(names(derived))) ||
      !.valid_ids(c(ids, names(derived))) || !.valid_ids(c(nodes, unname(derived))) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9_]*$", c(nodes, derived)))) {
    .model_stop("Use one group and one distinct scalar JAGS name per coordinate.")
  }
  if (!is.list(nulls) || (length(nulls) && (!.valid_ids(names(nulls)) ||
      !all(names(nulls) %in% ids) || !all(vapply(nulls, inherits, logical(1), "bt_law"))))) {
    .model_stop("Each null law must name a fitted coordinate.")
  }
  lapply(c(priors[names(nulls)], nulls), .require_proper, "the prior of a term that can be excluded")
  # The law of a parameter named by 'improper' states its improper prior up to
  # a factor that depends on the data or on other parameters. The distribution
  # given here replaces it in the program.
  if (length(improper) && (!is.character(improper) || anyNA(improper) || !.valid_ids(names(improper)) ||
      !all(names(improper) %in% setdiff(ids, c(names(nulls), names(aliases)))) ||
      !all(vapply(priors[names(improper)], .law_improper, NA)))) {
    .model_stop("Name each distribution in 'improper' by a parameter that has an improper prior and cannot be excluded.")
  }
  keys <- unique(groups)
  if (is.null(design) && any(vapply(c(priors, nulls),inherits,logical(1),"structured_law"))) {
    .model_stop("Structured terms require a regression design.")
  }
  if (is.null(design) && any(vapply(c(priors, nulls), function(law) {
    !is.null(attr(law, "multiply_by", exact = TRUE))
  }, logical(1)))) .model_stop("A formula multiplier requires bt_regression().")
  # 'replay_data' accompanies a likelihood whose sampling program differs
  # from the observations given all parameters.
  observed_data <- if (is.null(replay_data)) data else replay_data
  free <- !ids %in% budget$ids
  structured <- .structured_plan(design, priors[free], nulls[setdiff(names(nulls), budget$ids)], nodes[free], groups[free], scale, component_scales)
  if (!is.null(budget)) structured <- .budget_plan(structured, budget, stats::setNames(nodes, ids))
  gates <- structured$gates
  mass <- setNames(rep(1, length(keys)), keys)
  mass[names(structured$inclusion)] <- structured$inclusion
  code <- structured$code
  # Register the stochastic site where its statement is emitted. A
  # deterministic alias, point or compound law is never a scalar site.
  sites <- list()
  logit_nodes <- character()
  branch_logits <- list()
  mixtures <- list()
  declare <- function(law, node, id, index, state) {
    if (!inherits(law,"bt_mixture")) return(bt_law_jags(law,node))
    branch <- .mixture_code(law,node,paste0("btMix",index,state))
    mixtures[[id]][[state]] <<- branch$node
    branch$code
  }
  register <- function(node, id, law, gate=NULL, active=NULL) {
    # The sampler acts on the independent prior coordinate. Draws and
    # likelihood replay still use the physical correlation binding.
    if (inherits(law, "bt_correlation")) {
      node <- .correlation_primitive(node)
      law <- law$parameters$base
    }
    if (!is.null(law) && !.direct_site(law)) return(NULL)
    sites[[node]] <<- list(id=id,node=node,law=law,gate=gate,active=active)
  }
  for (key in names(structured$gates)) register(structured$gates[[key]],key,NULL)
  data <- c(data, structured$data)
  derived <- c(derived, structured$monitor)
  if (anyDuplicated(names(data)) || anyDuplicated(c(ids,names(derived)))) .model_stop("Duplicate model binding.")
  for (k in seq_along(keys)) {
    key <- keys[k]
    if (key %in% names(structured$inclusion)) next
    index <- which(groups == key)
    gated <- ids[index] %in% names(nulls)
    if (any(gated) && !all(gated)) .model_stop("A gate must cover its complete coefficient group.")
    if (all(gated)) {
      probs <- vapply(ids[index], function(id) {
        a <- priors[[id]]$weight
        b <- nulls[[id]]$weight
        stats::plogis(log(a) - log(b))
      }, numeric(1))
      if (length(unique(probs)) != 1L || probs[1L] <= 0 || probs[1L] >= 1) {
        .model_stop("Coefficients sharing a gate require the same representable prior odds.")
      }
      mass[key] <- probs[1L]
      gate <- paste0("btgate", k)
      gates[key] <- gate
      register(gate,key,NULL)
      code <- c(code, sprintf("%s ~ dbern(%.17g)", gate, mass[key]))
    }
    for (j in index) {
      id <- ids[j]
      if (id %in% names(aliases)) {
        code <- c(code, sprintf("%s <- %s",nodes[j],nodes[match(aliases[[id]],ids)]))
      } else if (!all(gated)) {
        law <- priors[[id]]
        if (.sparse_beta(law)) {
          # Save the logit. The reported probability can round to one, and
          # its complement cannot be recovered afterwards.
          base <- paste0("btOdds",j)
          logit_nodes[id] <- base
          code <- c(code, .beta_logit_code(base, law),
                    sprintf("%s <- ilogit(%s)", nodes[j],base))
        } else {
          register(nodes[j],id,law)
          code <- c(code, if (id %in% names(improper)) paste(nodes[j], "~", improper[[id]]) else declare(law, nodes[j], id, j, "on"))
        }
      } else {
        on <- paste0("bton", j)
        off <- paste0("btoff", j)
        if (.sparse_beta(priors[[id]])) {
          base <- paste0("btOnOdds", j)
          branch_logits[[id]]$on <- base
          code <- c(code, .beta_logit_code(base, priors[[id]]),
                    sprintf("%s <- ilogit(%s)", on, base))
        } else {
          register(on,id,priors[[id]],gate,1L)
          code <- c(code, declare(priors[[id]], on, id, j, "on"))
        }
        if (.sparse_beta(nulls[[id]])) {
          base <- paste0("btOffOdds", j)
          branch_logits[[id]]$off <- base
          code <- c(code, .beta_logit_code(base, nulls[[id]]),
                    sprintf("%s <- ilogit(%s)", off, base))
        } else {
          register(off,id,nulls[[id]],gate,0L)
          code <- c(code, declare(nulls[[id]], off, id, j, "off"))
        }
        code <- c(code, sprintf("%s <- %s * %s + (1 - %s) * %s", nodes[j], gate, on, gate, off))
      }
    }
  }
  if (!is.null(budget$gate_prior)) gate_prior <- c(.gate_priors(list(gate_prior = gate_prior)), list(budget$gate_prior))
  joints <- .gate_priors(list(gate_prior = gate_prior))
  if (!is.list(joints) || !is.null(gate_prior) && !length(joints)) .model_stop("Supply joint priors from bt_gate_prior().", "BayesTools_gate_prior_error")
  if (anyDuplicated(unlist(lapply(joints, function(own) { .gate_check(own); own$gates })))) {
    .model_stop("Every gate can have one joint prior.", "BayesTools_gate_prior_error")
  }
  for (own in joints) {
    joint <- own$gates
    if (!all(joint %in% names(gates)) || !isTRUE(all.equal(own$reference, mass[joint]))) {
      .model_stop("The joint prior needs the gates of this model with their inclusion probabilities.")
    }
    if (!is.null(own$stride)) {
      # An observation whose probability is the ratio of the joint prior to
      # the independent one. It is not part of the likelihood.
      suffix <- if ("btGateRatio" %in% names(data)) sum(startsWith(names(data), "btGateRatio")) + 1L else ""
      data[[paste0("btGateRatio", suffix)]] <- own$ratio
      data[[paste0("btGateAccepted", suffix)]] <- 1
      index <- paste(sprintf("%.0f * %s", own$stride, gates[joint]), collapse = " + ")
      # JAGS gives every element of an array with a random index a node.
      code <- c(code, sprintf("btGateAccepted%s ~ dbern(btelement(btGateRatio%s, 1 + %s))", suffix, suffix, index))
    }
  }
  bindings <- c(setNames(nodes, ids), derived)
  monitor <- c(unname(bindings), unname(gates), unname(logit_nodes),
               unlist(branch_logits, use.names = FALSE), unlist(mixtures, use.names = FALSE), structured$choice)
  if (anyDuplicated(monitor) || any(monitor %in% names(data))) .model_stop("Duplicate model binding.")
  body <- sub("^\\s*model\\s*\\{", "", syntax)
  program <- paste(c("model {", code, body), collapse = "\n")
  # When a prior generates a physical coordinate deterministically,
  # score the identical observation equations in a graph whose inputs
  # are those coordinates. Keep the prior graph out of this target.
  replay <- NULL
  physical_replay <- NULL
  laws <- c(priors, auxiliary)
  direct <- vapply(laws, function(law) law$distribution == "point" || .direct_site(law), logical(1))
  if (!length(gates) && !length(mixtures) && (!is.null(replay_data) || !all(direct) || length(auxiliary_charts) || length(logit_nodes))) {
    equations <- if (is.null(likelihood_body)) sub("\\}\\s*$", "", body) else likelihood_body
    input <- vapply(names(laws), function(id) {
      node <- bindings[[id]]
      if (id %in% names(aliases)) return(paste(node, "<-", bindings[[aliases[[id]]]]))
      if (laws[[id]]$distribution == "point") return(bt_law_jags(laws[[id]], node))
      # A writable scalar node. Its own density is never evaluated.
      paste(node, "~ dnorm(0,1)")
    }, "")
    for (id in names(auxiliary_charts)) {
      chart <- auxiliary_charts[[id]]
      input <- c(input, sprintf("%s <- %s + %s * %s", chart$node, chart$mean, chart$sd, bindings[[id]]))
    }
    replay <- list(program = paste(c("model {", input, equations, "}"), collapse = "\n"), data = observed_data)
  }
  if (length(gates) || length(mixtures)) {
    equations <- if (is.null(likelihood_body)) sub("\\}\\s*$", "", body) else likelihood_body
    input <- vapply(names(laws), function(id) {
      node <- bindings[[id]]
      if (id %in% names(aliases)) return(paste(node, "<-", bindings[[aliases[[id]]]]))
      same_point <- laws[[id]]$distribution == "point" &&
        (!id %in% names(nulls) || (nulls[[id]]$distribution == "point" &&
          identical(laws[[id]]$parameters$location, nulls[[id]]$parameters$location)))
      if (same_point) return(bt_law_jags(laws[[id]], node))
      paste(node, "~ dnorm(0,1)")
    }, "")
    for (id in names(auxiliary_charts)) {
      chart <- auxiliary_charts[[id]]
      input <- c(input, sprintf("%s <- %s + %s * %s", chart$node, chart$mean, chart$sd, bindings[[id]]))
    }
    physical_replay <- list(program = paste(c("model {", input, equations, "}"), collapse = "\n"), data = observed_data)
  }
  fields <- list(program = program, modules = if (grepl("dbtbetalogit|btelement|dbtflat|dbtreciprocal|dbtgammashape", program)) "BayesTools", data = data, priors = priors, replay = replay,
    physical_replay = physical_replay,
    logit_nodes = logit_nodes, branch_logits = branch_logits, mixtures = mixtures,
    nulls = nulls, groups = setNames(groups, ids), gates = gates, inclusion = mass,
    bindings = bindings, monitor = monitor, design = design,
    scale = scale, auxiliary = auxiliary, structured = structured, modifiers = modifiers,
    component_scales = component_scales, aliases = aliases, reduced = reduced, sites = sites, gate_prior = gate_prior, improper = improper)
  if (!is.null(budget$unit_variance)) fields$priors[[budget$id]] <- bt_total_budget_part(structure(fields, class = "bt_model"))
  bt_record("bt_model", fields)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior chains of a compiled model
#'
#' @section Model and estimand of posterior sampling:
#' For the prior measure \eqn{\Pi} including any additional factors and
#' observation likelihood \eqn{L}, the target of each chain is
#' \deqn{P(du\mid y)=\frac{L(y\mid u)\,\Pi(du)}{\int L(y\mid v)\,\Pi(dv)}.}
#' The denominator must be finite and positive. The output represents this
#' law through the monitored coordinates of `model`.
#'
#' @section Derivation:
#' 1. Supply `model$program` and `model$data` from `.compile_model()` to
#'    `bt_run()`. `.auxiliary_starts()` supplies defaults for latent variables
#'    and improper laws in `model$priors` once per owner. An improper
#'    auxiliary needs an explicit start under its generated JAGS node name.
#' 2. `.bind_fit()` retains each joint draw, including its gate states.
#'    `bt_refit()` extends these chains from their terminal states under
#'    the same target, optionally discarding the earlier rows.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R` and `tests/testthat/test-joint-design.R`
#' @noRd
bt_fit <- function(model, ..., samplers = NULL) {
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model)) {
    .model_stop("Expected a compiled model.")
  }
  controls <- list(...)
  if (!is.null(samplers)) {
    model <- .bind_samplers(model,samplers)
  }
  # No sampler of JAGS updates the group effects of several predictors.
  own <- names(Filter(function(x) x$effects > 0, model$reduced$predictors))
  sampled <- vapply(model$sampler_plan_spec$groups, function(group) max(0L, group$reduced$predictor), 0L)
  missing <- setdiff(own, names(model$reduced$predictors)[sampled])
  if (length(missing)) .model_stop(paste0("Declare a sampler of the random effects of '", missing[1L], "' with bt_gaussian_sampler()."), "BayesTools_sampler_unavailable")
  # Carry module ownership with the model even if another chain, or
  # another R session, supplies no modules at the next fit.
  required <- unique(c(model$modules, controls$modules, if (length(model$sampler_plan)) "BayesTools"))
  if (length(required)) {
    model <- bt_model_modules(model,required)
    controls$modules <- required
  }
  controls$inits <- .auxiliary_starts(model, controls$inits)
  execution <- do.call(bt_run, c(list(program = model$program, data = model$data, monitor = model$monitor,
                                      sampler_plan = model$sampler_plan_spec), controls))
  .bind_fit(model, execution, 1L)
}

# The first update replaces the latent variables of a likelihood.
# Without a start, JAGS averages 10,000 prior draws of every one of them.
.auxiliary_starts <- function(model, inits) {
  index <- grep("^btIndex[0-9]*$", names(model$data), value = TRUE)
  # An improper prior has no draws. The joint sampler does not depend on the start.
  improper <- names(Filter(.law_improper, model$priors[setdiff(names(model$priors), names(model$aliases))]))
  improper <- vapply(model$priors[improper], function(law) if (law$distribution == "flat") 0 else 1, 0)
  if (is.null(model$data$btStart) && !length(index) && !length(improper) || !(is.null(inits) || is.list(inits))) return(inits)
  starts <- c(as.list(stats::setNames(improper, model$bindings[names(improper)])),
              if (!is.null(model$data$btStart)) list(btLatent = model$data$btStart),
              stats::setNames(lapply(model$data[index], function(x) numeric(length(x))), sub("Index", "Effect", index, fixed = TRUE)))
  add <- function(x) c(x, starts[setdiff(names(starts), names(x))])
  if (length(inits) && all(vapply(inits, is.list, NA))) lapply(inits, add) else add(inits)
}

# See `bt_fit()` for the posterior target of continued chains.
bt_refit <- function(fit, sample, adapt = 0L, cores = 1L, discard_previous = FALSE, silent = NULL,
                     module_control = NULL) {
  .require_fit(fit)
  execution <- bt_extend(fit$execution, sample, adapt, cores, discard_previous, silent,
                         module_control)
  .bind_fit(fit$model, execution, fit$generation + 1L)
}

.require_fit <- function(fit) {
  if (!is.environment(fit) || !inherits(fit, "bt_fit") || !environmentIsLocked(fit) ||
      !identical(fit$schema, 1L)) {
    .model_stop("This analysis must be refitted with the new BayesTools.", "BayesTools_refit_required")
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inclusion and point masses of sampled rows
#'
#' Attach structural events to each retained draw.
#'
#' @section Model and estimand of the fitted population:
#' The population represents \eqn{n} joint draws by
#' \eqn{n^{-1}\sum_r\delta_{(\theta_r,G_r,A_r)}} with values \eqn{\theta_r},
#' raw inclusion events \eqn{G_r} and atom flags \eqn{A_r}. Each flag
#' records whether the selected law fixes the coordinate at a point.
#' Ordinary auxiliaries and other unclassified monitors retain `NA` (unknown).
#'
#' @section Derivation:
#' 1. Select `bindings` in chain order. Set `events` to true for ungated
#'    groups and to \eqn{G_{rk}=1} for an open sampled gate.
#' 2. Select the corresponding prior or null point flag. The fit stores
#'    mixture indices for each branch separately in `choices`. Use the
#'    selected branch's component to determine its point flag.
#'    For structured terms use the declared flags and `.structured_masks()`.
#' 3. Copy each owner's flag to its aliases. Pass `events` and `atoms`
#'    to `bt_draws()`.
#'
#' @section What must not change:
#' A continuous draw equal to a point value remains continuous. An included
#' branch can itself be a point.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
#' @noRd
.bind_fit <- function(model, execution, generation) {
  if (!identical(model$sampler_plan_spec$version, execution$sampler_plan$version)) {
    fields <- as.list.environment(model, all.names = TRUE)
    fields$sampler_plan_spec <- execution$sampler_plan
    model <- bt_record("bt_model", fields)
  }
  chains <- lapply(execution$chains, function(chain) {
    if (!all(model$monitor %in% colnames(chain))) .model_stop("A declared model coordinate was not returned.")
    part <- chain[, unname(model$bindings), drop = FALSE]
    colnames(part) <- names(model$bindings)
    part
  })
  n <- sum(vapply(chains, nrow, integer(1)))
  events <- matrix(TRUE, n, length(model$inclusion), dimnames = list(NULL, names(model$inclusion)))
  for (key in names(model$gates)) {
    x <- unlist(lapply(execution$chains, function(x) x[, model$gates[[key]]]), use.names = FALSE)
    if (length(x) != n || !all(x %in% 0:1)) .model_stop("A sampled inclusion gate has invalid states.")
    events[, key] <- x == 1
  }
  if (!is.null(model$structured$budget)) events <- .budget_events(model$structured$budget, events)
  atoms <- matrix(NA, n, length(model$bindings), dimnames = list(NULL, names(model$bindings)))
  for (id in names(model$priors)) {
    on <- events[, model$groups[[id]]]
    atoms[on, id] <- if (id %in% model$structured$ids) model$structured$atom[[id]] else
      model$priors[[id]]$distribution == "point"
    if (any(!on) && !id %in% model$structured$budget$ids) atoms[!on, id] <- model$nulls[[id]]$distribution == "point"
  }
  # The coordinates of a divided total are points without their terms and,
  # also those without a gate, without the total.
  budget <- model$structured$budget
  for (id in budget$ids) atoms[!events[, budget$id] | !events[, model$groups[[id]]], id] <- TRUE
  choices <- list()
  for (id in names(model$mixtures)) {
    active <- events[, model$groups[[id]]]
    for (state in names(model$mixtures[[id]])) {
      node <- model$mixtures[[id]][[state]]
      branch <- as.integer(unlist(lapply(execution$chains, function(x) x[,node]),use.names=FALSE))
      law <- if (state=="on") model$priors[[id]] else model$nulls[[id]]
      if (!all(branch %in% seq_along(law$laws))) .model_stop("Invalid mixture component index.")
      use <- active == (state=="on")
      points <- vapply(law$laws,function(x) x$distribution=="point",logical(1))
      atoms[use,id] <- points[branch[use]]
      choices[[id]][[state]] <- branch
    }
  }
  # The component of a mixture as the prior of a divided total is not a state of
  # the model, because its joint density sums over them.
  node <- model$structured$choice
  component <- if (!is.null(node)) as.integer(unlist(lapply(execution$chains, function(x) x[, node]), use.names = FALSE))
  if (length(model$structured$monitor)) {
    atoms[, names(model$structured$monitor)] <- .structured_masks(model$structured, events)
  }
  for (alias in names(model$aliases)) atoms[,alias] <- atoms[,model$aliases[[alias]]]
  source <- digest::digest(list(model$program, model$data, model$bindings, generation, execution$chains),
                           algo = "xxhash64", serializeVersion = 2L)
  population <- bt_draws(chains, events = events, atoms = atoms, generation = generation)
  bt_record("bt_fit", list(schema = 1L, model = model, execution = execution,
                           generation = generation, source = source,
                           population = population, events = events, choices = choices, total_component = component))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Contrasts of common posterior rows
#'
#' @section Model and estimand of a fitted projection:
#' Given joint coefficient draws \eqn{\theta_r} and contrast rows \eqn{w_j},
#' return the empirical law of \eqn{T_{rj}=w_j^\top\theta_r} and its point
#' membership, optionally conditional on inclusion. Inclusion is the union
#' of the raw events for the resolved groups \eqn{K_j}.
#' \deqn{E_{rj}=\bigvee_{k\in K_j}(G_{rk}=1).}
#' An ungated contributor or an empty group set selects all rows.
#'
#' @section Derivation:
#' 1. `.fold_aliases()` sums weights by owner. By default use the groups
#'    of nonzero sums from `.linear_contributors()`. For explicit `event`,
#'    `.event_groups()` instead maps named aliases to their owners' groups.
#'    Discard ungated groups containing only constants before the union.
#'    Gated points count under either rule.
#' 2. Form `inclusion` by testing for a positive sum of the gate indicators.
#'    Conditional contrasts must specify the same event. Keep the matching
#'    rows together with `bt_samples()` and compute `values` as
#'    \eqn{\mathrm{raw}\,W^\top} with contrast matrix \eqn{W}.
#' 3. With point flags \eqn{A_{rk}}, a sum of independent scalar sources
#'    within the branch is fixed exactly when
#'    \deqn{\sum_k (1-A_{rk})\,\mathbf{1}\{W_{jk}\ne0\}=0.}
#'    Recompute these point values with `.exact_dot_matrix()`.
#'    `.structured_projection()` also resolves cancellations of ordered
#'    increments with a shared allocation.
#'
#' @section What must not change:
#' Keep the original row identities. Equal observed event masks cannot
#' establish equality of the conditioning events.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-projection.R` and `tests/testthat/test-maths-regression.R`
#' @name bt_project
#' @noRd
NULL
#' Project a joint population and evaluate linear contrasts
#'
#' Resolve shared gates only after cancelling coefficients. The exact prior for a linear contrast uses independent Gaussian and constant coefficients. Region tests compare odds. Point tests compare prior to posterior density using a Gaussian kernel.
#'
#' @param fit A current fit.
#' @param model A model declaration.
#' @param weights Matrix of contrasts with coordinate names on its columns for a projection. For one test or prior law use a named numeric vector.
#' @param conditional Restrict both the prior and the draws to the specified event or to inclusion of at least one contributing term. An ungated constant shifts the contrast without opening the event. An ungated continuous term keeps all draws. A point alternative with an inclusion gate still contributes its gate.
#' @param event Optional group IDs. Conditional results then require the inclusion of at least one of these groups instead of a contributing term. Use the terms that a statement names when a change of units adds others to its contrast.
#' @param at A point. The result is then the connected part of the support that contains it. By default, a disconnected support is refused.
#' @param effects Whether the weights are those of the effects of the coefficients, as in [bt_effect_probability()].
#' @param connected Without `at`, whether to refuse a disconnected support. Otherwise the result is the outer range of its parts.
#' @param relation One of `"="`, `"<"` and `">"`.
#' @param threshold A finite null value.
#'
#' @returns `bt_project()` returns matrices `values` and `atom` with selected
#' draws in rows and contrasts in columns, row identities `rows`, and the
#' contributing groups `contributors`. The selection mask `event` and the
#' per-contrast inclusion matrix `included` refer to the full fit.
#' With `conditional = TRUE` all contrasts must use the same event.
#'
#' `bt_linear_law()` returns a data frame of component `probability`,
#' `mean` and `sd`. A point has SD zero. The law requires point or
#' untruncated normal components and enumerates at most 14 relevant gates.
#' `bt_continuous_support()` returns the two bounds after removing
#' structural point masses.
#'
#' `bt_test()` returns `log_bf`, `prior`, `posterior`, `rows`, `event`
#' and `groups`. For equality the log Bayes factor is the natural log
#' of prior density divided by posterior density, favoring the alternative.
#' Any point component rules out this density comparison. For a strict
#' inequality it is the log posterior odds of the specified region minus
#' its log prior odds. Both probabilities must be strictly between zero
#' and one. These calculations use fitted coordinates before effect
#' multipliers. The law and test condition by default, whereas the
#' projection and support use all models by default.
#' @rdname bt_project
#' @order 1
bt_project <- function(fit, weights, conditional = FALSE, event = NULL) {
  .require_fit(fit)
  if (!is.numeric(weights) || !is.matrix(weights) || !nrow(weights) || !ncol(weights) ||
      !.valid_ids(colnames(weights)) || !all(colnames(weights) %in% names(fit$model$groups)) ||
      any(!is.finite(weights))) .model_stop("Use a finite matrix with named coefficient columns.")
  if (!is.logical(conditional) || length(conditional) != 1L || is.na(conditional)) {
    .model_stop("Set conditional to TRUE or FALSE.")
  }
  opens <- if (!is.null(event)) .event_groups(fit$model, event = event)
  weights <- .fold_aliases(fit$model,weights)
  active <- weights != 0
  contributors <- lapply(seq_len(nrow(weights)), function(j) {
    .linear_contributors(fit$model, setNames(as.numeric(weights[j, ]), colnames(weights)))
  })
  required <- lapply(if (is.null(event)) contributors else rep(list(opens), nrow(weights)), function(keys) {
    if (!length(keys) || any(!keys %in% names(fit$model$gates))) return(TRUE)
    sort(keys)
  })
  inclusion <- vapply(required, function(keys) {
    if (isTRUE(keys)) return(rep(TRUE, nrow(fit$events)))
    rowSums(fit$events[, keys, drop = FALSE]) > 0
  }, logical(nrow(fit$events)))
  dim(inclusion) <- c(nrow(fit$events), nrow(weights))
  if (conditional && is.null(event) && nrow(weights) > 1L) {
    # Two distinct events can happen to contain exactly the same sampled
    # iterations. Their prior populations are still different.
    if (!all(vapply(required, identical, logical(1), required[[1L]]))) {
      .model_stop("These outputs have different inclusion events. Request them separately.")
    }
  }
  keep <- if (conditional) inclusion[, 1L] else rep(TRUE, nrow(inclusion))
  if (!any(keep)) .model_stop("No posterior draws satisfy this event.", "bt_empty_event")
  block <- bt_samples(fit$population, colnames(weights), event = if (conditional) keep)
  raw <- as.matrix(block)
  values <- raw %*% t(weights)
  mask <- bt_sample_masks(block)$atom
  atoms <- (!mask) %*% t(active) == 0
  for (j in seq_len(nrow(weights))) {
    if (any(atoms[, j])) {
      ar <- which(atoms[, j])
      act_j <- active[j, ]
      values[ar, j] <- .exact_dot_matrix(raw[ar, act_j, drop = FALSE], weights[j, act_j])
    }
  }
  if (length(fit$model$structured$ids)) {
    projected <- .structured_projection(fit, weights, keep, values, atoms)
    values <- projected$values
    atoms <- projected$atom
  }
  dimnames(atoms) <- dimnames(values)
  list(values = values, atom = atoms, event = keep, included = inclusion, rows = bt_sample_info(block),
       contributors = contributors)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Constant sampled coordinates
#'
#' @section Model and estimand of the frozen-coordinate diagnostic:
#' For a continuous prior coordinate let \eqn{I} contain its included
#' rows pooled across chains and \eqn{x_r} its sampled value, on the logit
#' scale for sparse beta laws. Flag the coordinate if
#' \deqn{|I|\ge\mathrm{minimum}\quad\mathrm{and}\quad x_r=x_{\min I}\ \mathrm{for\ all}\ r\in I.}
#'
#' @section Derivation:
#' Use `events` to select included rows and compare every value to the first.
#' The implementation skips points, declared structured atoms and all scalar
#' mixtures, even wholly continuous ones. Only IDs in `logit_nodes` use
#' logits, so gated beta coordinates and aliases can appear constant when
#' their probabilities in `bindings` round to a boundary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-r2-budget.R`
#' @name bt_frozen
#' @noRd
NULL
#' Find coordinates that never move
#'
#' Returns the names of the coordinates that have a continuous prior and the same
#' value in all draws of all chains. The potential scale reduction factor and the
#' effective sample size of such chains are undefined, so checks of these
#' statistics can miss them.
#'
#' @param fit a fit from [bt_fit()].
#' @param minimum the smallest number of draws that can show it.
#'
#' @details
#' Only draws that include a gated coordinate count. A sparse Beta variable is
#' checked on the logit scale when its logit is monitored in
#' `model$logit_nodes`. In mixtures, draws at a point component do not count.
#' Point laws and coordinates declared structurally fixed are skipped.
#'
#' @returns A character vector.
#'
#' @examples
#' \dontrun{
#' model <- bt_model("model { y ~ dnorm(mu, 1) }", list(y = 0.1),
#'                   list(mu = prior("normal", list(0, 1))))
#' fit <- bt_fit(model, chains = 2L, sample = 500L, seed = 31L)
#' bt_frozen(fit)
#' }
bt_frozen <- function(fit, minimum = 100L) {
  .require_fit(fit)
  model <- fit$model
  draws <- function(node) unlist(lapply(fit$execution$chains, function(chain) chain[, node]), use.names = FALSE)
  Filter(function(id) {
    law <- model$priors[[id]]
    if (identical(law$distribution, "point") || isTRUE(unname(model$structured$atom[id]))) return(FALSE)
    x <- draws(if (id %in% names(model$logit_nodes)) model$logit_nodes[[id]] else model$bindings[[id]])
    keep <- rep(TRUE, length(x))
    group <- model$groups[[id]]
    if (group %in% names(model$gates)) keep <- keep & fit$events[, group]
    # The spikes of a mixture repeat their value by design.
    if (inherits(law, "bt_mixture")) {
      points <- vapply(law$laws, function(part) part$distribution == "point", NA)
      keep <- keep & !points[fit$choices[[id]]$on]
    }
    x <- x[keep]
    length(x) >= minimum && all(x == x[1L])
  }, intersect(names(model$priors), names(model$bindings)))
}

bt_drop_module_cache <- function(fit) {
  .require_fit(fit)
  if (is.null(fit$execution$module_state)) return(fit)
  record <- .engine_validate(fit$execution)
  record$module_state <- NULL
  fields <- as.list.environment(fit, all.names=TRUE)
  fields$execution <- .engine_stamp(record)
  bt_record("bt_fit",fields)
}

#' @rdname bt_mixture
#' @order 4
bt_model_modules <- function(model, modules) {
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model) ||
      !is.character(modules) || !is.null(dim(modules)) ||
      anyNA(modules) || any(!grepl("^[A-Za-z][A-Za-z0-9.]*$", modules))) {
    .model_stop("Declare JAGS modules by their package names.")
  }
  required <- unique(c(model$modules, modules))
  if (identical(required, model$modules)) return(model)
  fields <- as.list.environment(model, all.names = TRUE)
  fields$modules <- required
  bt_record("bt_model", fields)
}

bt_model_add_monitors <- function(model, monitors) {
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model)) {
    .model_stop("Expected a compiled model.")
  }
  if (!is.character(monitors) || !is.null(dim(monitors)) || anyNA(monitors) ||
      any(!nzchar(monitors)) || anyDuplicated(monitors) ||
      any(!grepl("^[A-Za-z][A-Za-z0-9_]*(\\[[0-9]+(,[0-9]+)*\\])?$", monitors))) {
    .model_stop("Supply distinct valid JAGS monitor names.")
  }
  if (!length(monitors)) return(model)
  if (any(monitors %in% model$monitor) || any(monitors %in% names(model$data))) {
    .model_stop("Duplicate model monitor binding.")
  }
  fields <- as.list.environment(model, all.names = TRUE)
  fields$monitor <- c(fields$monitor, unname(monitors))
  bt_record("bt_model", fields)
}
