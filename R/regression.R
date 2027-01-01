# Record the multiplier once on the contribution, never on a sampled
# coefficient. Scale hyperparameters are already expressed in model units.
# See `bt_contributions()` for the multipliers selected here.
.formula_modifiers <- function(design, priors, nulls) {
  input <- function(law) attr(law, "multiply_by", exact = TRUE)
  result <- list()
  for (id in names(priors)) {
    value <- input(priors[[id]])
    other <- input(nulls[[id]])
    if (is.null(value) && is.null(other)) next
    if (!id %in% design$ids || design$terms[match(id, design$ids)] == "intercept") {
      .model_stop("A formula multiplier needs a location slope.")
    }
    if (!is.null(other) && !identical(other, value)) .model_stop("A term and its null require the same multiplier.")
    if (!is.null(nulls[[id]]) && is.null(other) &&
        !(nulls[[id]]$distribution == "point" && nulls[[id]]$lower == 0)) {
      .model_stop("Specify the same multiplier on both active and null laws.")
    }
    if (is.character(value)) {
      if (length(value) != 1L || !value %in% setdiff(names(priors), design$ids) ||
          inherits(priors[[value]], "structured_law")) {
        .model_stop("Use one scalar parameter outside the location formula as a multiplier.")
      }
    } else if (!.law_scalar(value)) .model_stop("A formula multiplier must be a finite number or parameter name.")
    if (!is.numeric(value) || value != 1) result[[id]] <- unname(value)
  }
  result
}

# These matrices include columns only for the chosen location design.
# In particular, bridge callers may supply auxiliary dimensions.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Location coefficients in predictor units
#'
#' @section Model and estimand of a slope contribution:
#' For draw \eqn{r} of the fitted coefficients \eqn{b_r}, let
#' \eqn{m_{rj}} be one, a fixed multiplier or a parameter in that draw.
#' The formula coefficient of column \eqn{j} is \eqn{c_{rj}=m_{rj}b_{rj}},
#' before any replacement by `gaussian$coefficients`.
#'
#' @section Derivation:
#' Select the design columns of `draws` in fitted order and multiply each
#' marked column by its constant or the column named in `model$modifiers`.
#'
#' @section What must not change:
#' `.formula_modifiers()` assigns one multiplier across branches. The prior
#' and bridge still use the raw coefficient.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
#' @noRd
bt_contributions <- function(model, draws) {
  if (!inherits(model, "bt_model") || is.null(model$design)) .model_stop("Supply a fitted regression specification.")
  ids <- model$design$ids
  if (!is.matrix(draws) || !is.numeric(draws) || !nrow(draws) || !.valid_ids(colnames(draws)) ||
      !all(ids %in% colnames(draws))) .model_stop("Supply the raw coefficient matrix with fitted coordinate names.")
  values <- draws[, ids, drop = FALSE]
  for (id in names(model$modifiers)) {
    multiplier <- model$modifiers[[id]]
    if (is.character(multiplier)) {
      if (!multiplier %in% colnames(draws)) .model_stop(paste("Missing formula multiplier", multiplier))
      multiplier <- draws[, multiplier]
    }
    values[, id] <- values[, id] * multiplier
  }
  if (any(!is.finite(values))) .model_stop("Formula contributions exceed numeric range.")
  values
}

# A raw coefficient remains in its own units. Its centering shift enters
# lower-order terms on the contribution scale. Equal modifiers on both
# terms cancel identically, even when their current value is zero.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Original units with slope multipliers
#'
#' Recover coefficients for unscaled predictors while retaining each
#' slope's declared units.
#'
#' @section Model and estimand of the original coefficient inputs:
#' For one draw let \eqn{b} be the raw coefficients, \eqn{D} the diagonal
#' matrix of their multipliers and \eqn{X} the fitted design. With original
#' design \eqn{X_0}, seek inputs \eqn{a} such that
#' \eqn{X_0 D_0 a=XDb}, where \eqn{D_0} keeps the slope multipliers and
#' uses one for an induced constant.
#'
#' @section Derivation:
#' 1. `bt_basis()` gives `basis` \eqn{M} with \eqn{X=X_0 M}.
#'    Form `effective` by `bt_contributions()` and start `result` at
#'    \eqn{MDb}. This supplies all rows without a multiplier.
#' 2. On a modified row \eqn{j}, all incoming terms must share its
#'    declared multiplier. Factor it out before evaluation.
#'    \deqn{(MDb)_j=m_j\sum_k M_{jk}b_k,\qquad a_j=\sum_k M_{jk}b_k.}
#'    For example, \eqn{m b(x-c)/s} gives slope input \eqn{b/s} and
#'    intercept shift \eqn{-m b c/s}.
#'
#' @section What must not change:
#' Use `raw` for the factored sum even at \eqn{m_j=0}. Equality of two
#' sampled values does not establish a shared multiplier.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/regression-inputs.wl` and `tests/testthat/test-joint-design.R`
#' @noRd
bt_basis_inputs <- function(model, draws) {
  effective <- bt_contributions(model, draws)
  basis <- bt_basis(model$design)
  raw <- draws[, colnames(basis), drop = FALSE]
  result <- effective %*% t(basis)
  for (id in names(model$modifiers)) {
    incoming <- names(which(basis[id, ] != 0))
    if (!all(vapply(incoming, function(key) identical(model$modifiers[[key]], model$modifiers[[id]]),
                    logical(1)))) {
      .model_stop("The centering shift combines different multipliers. Request standardized coefficients.",
                  "BayesTools_design_basis_unavailable")
    }
    result[, id] <- raw %*% basis[id, ]
  }
  if (any(!is.finite(result))) .model_stop("Original-unit coefficients exceed numeric range.")
  result
}

# A design has one owner. The compiler and prediction both use its exact
# columns, even when JAGS needs different internal identifiers.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Regression likelihood and prior coordinates
#'
#' Bind the training design to the observation model and its replay.
#'
#' @section Model and estimand of the regression posterior:
#' Given design \eqn{X} and data \eqn{y}, let \eqn{u} include coefficients,
#' gates, scales and explicit auxiliaries. The default formula contribution
#' is \eqn{\eta=Xc}, with \eqn{c_j=m_j b_j} for raw coefficient \eqn{b_j}
#' and multiplier \eqn{m_j}. Gaussian, latent and row likelihoods can
#' replace \eqn{c} with `gaussian$coefficients`. For a common SD with
#' log-scale slopes \eqn{\gamma} and slope design rows \eqn{S_i},
#' \deqn{\sigma_i=\tau\exp(S_i\gamma),\qquad p(u\mid y)\propto L(y\mid\eta,\sigma,u)\,F(y,u)\,\pi(u).}
#' The caller defines the joint likelihood. Separate component SDs can
#' replace the common scale. The factor \eqn{F} is one unless an improper
#' prior has a replacement. A Gaussian reduction targets the marginal
#' posterior after integrating the group innovations.
#'
#' @section Derivation:
#' 1. Expand term priors to `design$ids`. Bind each alias to its owner.
#'    The rank screen takes the original design columns selected by
#'    `.law_improper()`. A null direction leaves \eqn{Xb} unchanged.
#'    The screen can reject a proper posterior because it ignores multipliers,
#'    observations using aliases and replacement factors. Full rank alone
#'    does not establish propriety.
#' 2. `contribution` uses the same multipliers as `bt_contributions()`.
#'    Sum its products with `X` to form `eta`. For `scale`, exponentiate
#'    the sum over `XS` and multiply by the natural SD `tau` to get
#'    `spread`. The compiler allows negative `spread` because it checks
#'    neither the prior nor the null of the common `tau` for nonnegative
#'    support. If `improper` replaces the prior of `tau`, `relative`
#'    exposes \eqn{\exp(S_i\gamma)} to the factor without depending on
#'    \eqn{\tau}. The prior stays on \eqn{\tau}, so this calculation
#'    requires no density transformation. See `bt_component_scales()`
#'    for the alternative predictors.
#' 3. For `bt_gaussian()`, `.gaussian_code()` binds `btBeta` (possibly
#'    replaced by `gaussian$coefficients`), `btScale` \eqn{s} and
#'    relative `btLoading` \eqn{A}. With offset \eqn{o}, group design
#'    \eqn{Z}, relative precision \eqn{W} and independent standard normal
#'    vectors \eqn{z,e}, the model is
#'    \deqn{y=o+X\beta+sZA z+sW^{-1/2}e.}
#'    Put \eqn{r=W^{1/2}(y-o-X\beta)/s}, \eqn{B=W^{1/2}ZA},
#'    \eqn{H=I+B^\top B} and \eqn{h=B^\top r}. Completing the square gives
#'    \deqn{\|r-Bz\|^2+\|z\|^2=r^\top r-h^\top H^{-1}h+(z-H^{-1}h)^\top H(z-H^{-1}h).}
#'    Integrating cancels the normal prior constant and leaves the
#'    determinant factor \eqn{|H|^{-1/2}}. The reduced observation node
#'    scores the same density as `bt_gaussian_loglik()`.
#'    \deqn{L=(2\pi s^2)^{-n/2}|W|^{1/2}|H|^{-1/2}\exp[-(r^\top r-h^\top H^{-1}h)/2].}
#'    No group column is sampled in this fit. For each retained parameter
#'    row `bt_gaussian_effects()` can recover a joint draw of
#'    \eqn{z\mid y,\beta,s,A\sim N(H^{-1}h,H^{-1})}. Physical effects
#'    are \eqn{sAz}.
#' 4. With `bt_latent_gaussian()` the Gaussian update instead conditions
#'    on augmented row statistics. Keep conditional innovations as
#'    `auxiliary` and supply the original observation equations for `replay`.
#'    With `bt_rows()`, `.rows_code()` builds the predictors and replay
#'    conditional on the explicit group innovations. Both routes score
#'    the original rows given the effects.
#' 5. Pass the observation body, input data and sources to `.compile_model()`.
#'    Ordinary auxiliary laws use `.auxiliary_statements()`. Replay of
#'    a bound effect uses the saved innovation in the same position.
#'
#' @section What must not change:
#' A reduction replaces the observation statements. Include each observation
#' once. Keep the residual SD outside the Gaussian factorization. The reduced
#' route excludes separate scale designs and `improper` replacements.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-regression.R`, `tests/testthat/test-gaussian-reduced.R`,
#' `tests/testthat/test-latent-sampler.R` and `tests/testthat/test-rows.R`
#' @noRd
bt_regression <- function(design, likelihood, data, priors, nulls = list(), derived = character(),
                          scale = NULL, auxiliary = list(), component_scales = NULL, auxiliary_charts = NULL,
                          aliases = NULL, expanded = FALSE, gaussian = NULL, gate_prior = NULL, improper = NULL, budget = NULL) {
  .design_check(design)
  if (!is.null(gaussian) && (!is.null(scale) || length(component_scales))) {
    .model_stop("The reduced Gaussian likelihood has one residual SD.")
  }
  if (!is.null(gaussian) && length(improper)) {
    .model_stop("The reduced Gaussian likelihood does not support 'improper'.")
  }
  if (!isTRUE(expanded) && !isFALSE(expanded)) .model_stop("Supply TRUE or FALSE for 'expanded'.")
  if (!is.null(scale) && !is.null(component_scales)) .model_stop("Choose a common or component-specific SD.")
  .check_component_scales(component_scales, nrow(design$matrix), priors)
  extra <- c(scale$ids, unlist(lapply(component_scales, function(root) root$ids), use.names = FALSE))
  all_keys <- union(names(priors), names(nulls))
  priors <- .expand_priors(design, priors, extra, expanded = expanded, context_keys = all_keys)
  if (length(nulls)) nulls <- .expand_priors(design, nulls, extra, expanded = expanded, context_keys = all_keys)
  if (!is.null(budget)) {
    if (!inherits(budget, "bt_total_budget") || !all(setdiff(budget$ids, budget$id) %in% design$ids)) .total_stop("Supply a bt_total_budget() of this design.")
    if (!.budget_matches(budget, design)) .total_stop("The division of the total SD belongs to another design. Declare it with the design of the regression.")
    if (any(scale$terms != "intercept") && is.null(budget$unit_variance) || length(component_scales) || !is.null(gaussian)) {
      .total_unavailable("The residual of a divided total SD is one SD of the likelihood.")
    }
    own <- function(laws, declared) all(vapply(intersect(names(laws), budget$ids), function(id) identical(laws[[id]], declared[[id]]), NA))
    if (!own(priors, budget$priors) || !own(nulls, budget$nulls)) {
      .total_stop("The coordinates of a divided total SD have no priors of their own.")
    }
    priors[budget$ids] <- budget$priors[budget$ids]
    nulls[names(budget$nulls)] <- budget$nulls
  }
  # A second use of an existing coordinate has one law and one stochastic
  # node. Only a fixed-effect source can own an additional scalar alias.
  if (!is.null(aliases)) {
    if (!is.character(aliases) || !length(aliases) || !.valid_ids(names(aliases)) ||
        any(names(aliases) %in% c(design$ids,extra)) || !all(aliases %in% design$ids) ||
        any(c(aliases,names(aliases)) %in% names(nulls))) {
      .model_stop("Bind each scalar alias to one ungated regression coordinate.")
    }
    for (key in names(aliases)) {
      owner <- priors[[aliases[[key]]]]
      if (!inherits(owner,"bt_law") || inherits(owner,"structured_law") ||
          !is.null(attr(owner,"multiply_by",exact=TRUE)) ||
          (!is.null(priors[[key]]) && !identical(priors[[key]],owner))) {
        .model_stop("An alias inherits its scalar source law without modifications.")
      }
      priors[[key]] <- owner
    }
  }
  if (!is.character(likelihood) || (!length(likelihood) && is.null(gaussian)) || anyNA(likelihood)) {
    .model_stop("Supply JAGS statements for the likelihood.")
  }
  if (!all(design$ids %in% names(priors)) || any(c("X", "N") %in% names(data))) {
    .model_stop("Provide one law for each design coordinate. X and N belong to the design.")
  }
  .check_coding(design, priors, nulls)
  for (own in c(if (!is.null(scale)) list(scale), lapply(component_scales, `[[`, "design"))) {
    slopes <- own$ids[own$terms != "intercept"]
    for (laws in list(priors, nulls)) .check_term_priors(own, laws[intersect(names(laws), slopes)])
    .check_coding(own, priors, nulls)
  }
  if (any(unlist(lapply(.gate_priors(list(gate_prior = gate_prior)), function(prior) if (is.list(prior)) prior$total)) %in% design$terms)) {
    .model_stop("The total gate must own a coordinate that multiplies the effects of the other gates, not a coefficient.")
  }
  # Flat priors of coefficients that the data cannot separate
  flat <- vapply(priors[design$ids], .law_improper, NA)
  if (any(flat)) {
    columns <- design$matrix[, flat, drop = FALSE]
    size <- sqrt(colSums(columns^2))
    if (any(size == 0) || qr(columns / rep(size, each = nrow(columns)), tol = 1e-9)$rank < ncol(columns)) {
      .model_stop("The posterior is improper. The data do not determine all coefficients with flat priors. Use proper priors.",
                  c("BayesTools_improper_posterior", "BayesTools_prior_improper"))
    }
  }
  # Scale predictors multiply a positive standard deviation. The intercept
  # has its own law on the natural scale, including its normalization.
  ids <- design$ids
  nodes <- paste0("coefficient", seq_along(ids))
  groups <- design$terms
  modifiers <- .formula_modifiers(design, priors, nulls)
  contribution <- nodes
  for (id in names(modifiers)) {
    j <- match(id, ids)
    multiplier <- modifiers[[id]]
    if (is.character(multiplier)) {
      if (multiplier %in% extra) .model_stop("Use a scalar multiplier outside either formula.")
    } else multiplier <- .law_number(multiplier)
    contribution[j] <- sprintf("(%s) * %s", multiplier, nodes[j])
  }
  terms <- paste(sprintf("%s * X[i,%d]", contribution, seq_along(nodes)), collapse = " + ")
  code <- sprintf("for(i in 1:N){ eta[i] <- %s }", terms)
  inputs <- list(N = nrow(design$matrix), X = unname(design$matrix))
  reduced <- replay <- NULL
  if (!is.null(gaussian)) {
    reduced <- (if (.rows_check(gaussian$likelihood)) .rows_code else .gaussian_code)(gaussian, contribution, auxiliary, design, priors[setdiff(names(priors), names(nulls))])
    if (isTRUE(gaussian$likelihood$weighted) && any(vapply(priors, function(law) identical(law$family, "g"), NA))) {
      .structured_stop("A shared g prior needs equal observation weights and numbers of trials.")
    }
    code <- character()
    if (!is.null(reduced$replay)) {
      if (length(auxiliary_charts)) .model_stop("Integrated group effects have no centered coordinates.")
      replay <- list(body = c(likelihood, reduced$replay), data = c(if (!reduced$complete) inputs, reduced$replay_data, data))
    }
    likelihood <- c(likelihood, reduced$code)
    inputs <- reduced$data
  }
  if (!is.null(scale)) {
    .design_check(scale)
    slopes <- which(scale$terms != "intercept")
    if (nrow(scale$matrix) != inputs$N || !"intercept" %in% scale$terms ||
        !"tau" %in% names(priors) || !all(scale$ids[slopes] %in% names(priors))) {
      .model_stop("The scale design requires aligned rows, tau and one prior per slope.")
    }
    terms <- "0"
    if (length(slopes)) {
      scale_nodes <- paste0("scaleB", seq_along(slopes))
      inputs$XS <- unname(scale$matrix[, slopes, drop = FALSE])
      ids <- c(ids, scale$ids[slopes])
      nodes <- c(nodes, scale_nodes)
      groups <- c(groups, paste0("scale:", scale$terms[slopes]))
      terms <- paste(sprintf("%s * XS[i,%d]", scale_nodes, seq_along(slopes)), collapse = " + ")
    }
    # tau may depend on the relative SDs, but not on their product.
    code <- c(code, if ("tau" %in% names(improper) || !is.null(budget)) sprintf("for(i in 1:N){ relative[i] <- exp(%s); spread[i] <- tau * relative[i] }", terms) else
      sprintf("for(i in 1:N){ spread[i] <- tau * exp(%s) }", terms))
  }
  for (j in seq_along(component_scales)) {
    root <- component_scales[[j]]
    if (!is.null(nulls[[root$id]]) && nulls[[root$id]]$lower < 0) .model_stop("An SD null must be nonnegative.")
    terms <- "0"
    if (length(root$ids)) {
      columns <- seq_along(root$ids)
      prefix <- paste0("componentX", j)
      inputs[[prefix]] <- unname(root$design$matrix[, root$ids, drop = FALSE])
      beta <- paste0("componentB", j, "s", columns)
      ids <- c(ids, root$ids)
      nodes <- c(nodes, beta)
      groups <- c(groups, root$groups)
      terms <- paste(sprintf("%s * %s[i,%d]", beta, prefix, columns), collapse = " + ")
    }
    source <- root$id
    if (length(root$axis_ids)) {
      if (!all(root$axis_ids %in% names(priors)) || anyDuplicated(root$axis_ids)) {
        .model_stop("Invalid independent SD coordinates.")
      }
      source <- sprintf("sqrt((%s)/%d)", paste0(root$axis_ids,"^2",collapse=" + "), length(root$axis_ids))
    }
    code <- c(code, sprintf("for(i in 1:N){ %s[i] <- %s * exp(%s) }", root$node, source, terms))
  }
  additional <- setdiff(names(priors), ids)
  if (any(additional %in% groups) || anyDuplicated(ids)) .model_stop("The parameter names overlap.")
  ids <- c(ids, additional)
  nodes <- c(nodes, additional)
  groups <- c(groups, additional)
  predictor <- code
  if (!length(auxiliary) && length(auxiliary_charts)) .model_stop("Auxiliary charts require auxiliary laws.")
  if (length(auxiliary)) {
    if (!.valid_ids(names(auxiliary)) || any(names(auxiliary) %in% ids)) .model_stop("Invalid auxiliary IDs.")
    aux_nodes <- paste0("auxiliary", seq_along(auxiliary))
    code <- c(code, if (is.null(replay)) .auxiliary_statements(auxiliary, aux_nodes, auxiliary_charts) else
      sprintf("%s <- %s", aux_nodes, reduced$auxiliary))
    derived <- c(derived, setNames(aux_nodes, names(auxiliary)))
  }
  syntax <- paste(c("model {", code, likelihood, "}"), collapse = "\n")
  model <- .compile_model(syntax, c(inputs, data), priors[ids], nodes, groups, nulls,
                 derived, design, scale, auxiliary, modifiers, component_scales, aliases,
                 likelihood_body=if (is.null(replay)) c(predictor,likelihood) else replay$body,
                 auxiliary_charts=auxiliary_charts, replay_data=replay$data, reduced=reduced$terms, gate_prior=gate_prior, improper=improper, budget=budget)
  if (is.null(gaussian) && !length(model$structured$grams)) model else bt_model_modules(model, "BayesTools")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Formula contribution at supplied settings
#'
#' @section Model and estimand of the formula value:
#' For each joint coefficient draw \eqn{r} and predictor setting \eqn{i},
#' return the original formula value \eqn{\eta_{ri}=\sum_j X_{ij}m_{rj}b_{rj}}.
#' It excludes replacement expressions, offsets and group effects, so it
#' can differ from the fitted predictor.
#'
#' @section Derivation:
#' Multiply the rows from `bt_contributions()` by the transpose of the
#' training matrix or the matrix `bt_design_at()` makes with the fitted basis.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-design.R` and `tests/testthat/test-maths-regression.R`
#' @noRd
bt_formula_at <- function(fit, newdata = NULL, coefficients = NULL) {
  .require_fit(fit)
  design <- fit$model$design
  .design_check(design)
  X <- if (is.null(newdata)) design$matrix else bt_design_at(design, newdata)
  modifiers <- fit$model$modifiers
  sources <- unlist(Filter(is.character, modifiers), use.names = FALSE)
  required <- unique(c(design$ids, sources))
  if (is.null(coefficients)) {
    coefficients <- as.matrix(bt_samples(fit$population, required))
  } else if (!is.matrix(coefficients) || !setequal(colnames(coefficients), required)) {
    .model_stop("Supply one column per fitted design coordinate and any named formula multiplier.")
  }
  bt_contributions(fit$model, coefficients) %*% t(X)
}

# The laws of a design with a declared contrast need the coding of their term.
.check_coding <- function(design, priors, nulls) {
  for (j in seq_along(design$ids)) {
    id <- design$ids[j]
    term <- design$terms[j]
    factors <- intersect(names(design$contrast), design$variables[design$columns[j, ] > 0L])
    assigned <- design$term_contrast[[term]]
    if (length(design$promoted[[term]])) assigned <- c(assigned, "treatment")
    for (law in list(priors[[id]], nulls[[id]])) {
      if (!inherits(law,"structured_law") && !is.null(law$contrast) &&
          !(law$distribution == "point" && law$lower == 0) &&
          (!length(factors) || !law$contrast %in% assigned)) {
        .model_stop(paste("The factor coding for", id, "does not agree with its fitted design."))
      }
    }
  }
}

# Each component owns one scalar SD and its own log-linear design.
# The same descriptors are used by the JAGS writer and by replay.
.check_component_scales <- function(roots, n, priors) {
  if (is.null(roots)) return(invisible(NULL))
  if (!is.list(roots) || !length(roots) || !.valid_ids(names(roots))) {
    .model_stop("Supply distinct named SD component descriptions.")
  }
  ids <- nodes <- prefixes <- character()
  for (root in roots) {
    if (!is.list(root)) .model_stop("Each SD component needs a design and scalar source.")
    d <- root$design
    .design_check(d)
    if (!all(vapply(list(root$id, root$node, root$prefix), function(x) length(x) == 1L &&
                     .valid_ids(x), logical(1))) ||
        !all(grepl("^[A-Za-z][A-Za-z0-9_]*$", c(root$id, root$node))) ||
        nrow(d$matrix) != n || d$terms[1L] != "intercept" ||
        !identical(root$ids, d$ids[-1L]) ||
        !identical(root$groups, if (length(root$ids)) paste0(root$prefix, d$terms[-1L]) else character()) ||
        !all(c(root$id, root$ids) %in% names(priors)) || priors[[root$id]]$lower < 0) {
      .model_stop("Each component requires an aligned SD intercept and matching log-linear slope declarations.")
    }
    ids <- c(ids, root$id, root$ids)
    nodes <- c(nodes, root$node)
    prefixes <- c(prefixes, root$prefix)
  }
  if (anyDuplicated(c(nodes, ids)) || anyDuplicated(prefixes)) {
    .model_stop("A scale coordinate or group prefix belongs to more than one component.")
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Component standard deviations at predictor settings
#'
#' @section Model and estimand of a component SD:
#' For component \eqn{k}, draw \eqn{r} and setting \eqn{i}, the SD is
#' \deqn{\sigma_{kri}=s_{kr}\exp(X_{ki}\gamma_{kr}),}
#' where \eqn{X_{ki}} excludes the intercept, \eqn{\gamma_{kr}} contains
#' log SD slopes and \eqn{s_{kr}\ge0} is the natural baseline SD.
#' Not stated in the component specification is how to combine separate
#' axis SDs into one baseline.
#'
#' @section Derivation:
#' 1. Without `axis_ids`, use `root$id` for `base`. With separate axes
#'    the scalar column is still required, but `base` is the RMS of the axis SDs,
#'    \eqn{s_{kr}=\sqrt{\sum_{a=1}^q s_{kra}^2/q}}, matching the scale
#'    factored out by `evaluate_covariance_factors()`.
#' 2. Multiply the slope draws by the transposed slope design to get `eta`.
#'    Multiply `base` by `exp(eta)`, repeating the baseline unchanged when
#'    there are no slopes. `bt_regression()` writes the same expression.
#'
#' @section What must not change:
#' A zero baseline gives zero at every setting. Apply the exponential to
#' the SD before forming any variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-design.R`
#' @noRd
bt_component_scales <- function(model, draws, newdata = NULL) {
  if (!inherits(model, "bt_model") || !length(model$component_scales) ||
      !is.matrix(draws) || !is.numeric(draws) || !nrow(draws) || !.valid_ids(colnames(draws))) {
    .model_stop("Supply a component regression and its named draw matrix.")
  }
  lapply(model$component_scales, function(root) {
    if (!all(c(root$id, root$ids) %in% colnames(draws))) .model_stop("Missing SD coordinates.")
    d <- root$design
    X <- if (is.null(newdata)) d$matrix else bt_design_at(d, newdata)
    base <- if (length(root$axis_ids)) sqrt(rowMeans(draws[, root$axis_ids, drop=FALSE]^2)) else
      as.numeric(draws[,root$id])
    result <- if (!length(root$ids)) matrix(base, nrow(draws), nrow(X)) else {
      eta <- draws[, root$ids, drop = FALSE] %*% t(X[, root$ids, drop = FALSE])
      # The closed branch is exactly zero regardless of unused slopes.
      eta[base == 0, ] <- 0
      base * exp(eta)
    }
    if (any(!is.finite(result) | result < 0 | (result == 0 & base > 0))) {
      .model_stop(paste("The component SD is outside numeric range for", root$id))
    }
    result
  })
}

# A centered Gaussian may be a more convenient sampled coordinate than
# its innovation. Keep the latter as the public variable and bridge input.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Centered sampling of a normal innovation
#'
#' @section Model and estimand of a centered auxiliary:
#' Conditional on the model parameters, let \eqn{z\sim N(0,1)} and
#' \eqn{u=\mu+s z} for \eqn{s>0}. Sample the physical value \eqn{u}
#' while retaining the standard normal innovation for output and evidence.
#'
#' @section Derivation:
#' 1. The inverse is \eqn{z=(u-\mu)/s} with derivative \eqn{1/s}.
#'    Thus the density at `chart$node` is
#'    \deqn{p(u\mid\mu,s)=\frac{1}{s\sqrt{2\pi}}\exp[-(u-\mu)^2/(2s^2)].}
#'    Emit `dnorm` with mean `chart$mean` and precision \eqn{s^{-2}}.
#' 2. Store the inverse in `nodes[i]`. Replay reconstructs \eqn{u}.
#'    In innovation coordinates \eqn{du=s\,dz} cancels the density's
#'    \eqn{1/s}, leaving the standard normal law for `.bridge_binding()`.
#'
#' @section What must not change:
#' The center and scale cannot depend on this innovation. An uncharted
#' auxiliary keeps its law from `bt_law_jags()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/regression-inputs.wl` and `tests/testthat/test-auxiliary-charts.R`
#' @noRd
.auxiliary_statements <- function(laws, nodes, charts) {
  if (!is.null(charts) && (!is.list(charts) ||
      (length(charts) && (!.valid_ids(names(charts)) || !all(names(charts) %in% names(laws)))))) {
    .model_stop("Name each auxiliary chart by an existing standard-normal auxiliary.")
  }
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) &&
    grepl("^[A-Za-z][A-Za-z0-9_]*$", x)
  statements <- vapply(seq_along(laws), function(i) {
    id <- names(laws)[i]
    law <- laws[[i]]
    if (!id %in% names(charts)) return(bt_law_jags(law, nodes[i]))
    chart <- charts[[id]]
    if (!identical(law, prior("normal", list(0, 1))) || !is.list(chart) ||
        length(chart) != 3L || !setequal(names(chart), c("node", "mean", "sd")) ||
        !scalar(chart$node) || !scalar(chart$sd) ||
        !(scalar(chart$mean) || identical(chart$mean, "0"))) {
      .model_stop("A centered auxiliary requires a standard Normal law and scalar node, mean and sd names.")
    }
    sprintf("%s ~ dnorm(%s,pow(%s,-2))\n%s <- (%s - %s) / %s", chart$node, chart$mean, chart$sd,
            nodes[i], chart$node, chart$mean, chart$sd)
  }, "")
  if (length(charts) && anyDuplicated(c(nodes, vapply(charts, function(chart) chart$node, "")))) {
    .model_stop("Sampled auxiliary nodes must have distinct names.")
  }
  statements
}
