# One versioned schema for neutral marker observations. Sampler metadata live on
# the graph, so unrelated models cannot inherit policy from this fit.
.encode_sampler_spec <- function(group_id, method_id, site_id, group_size,
                                 role_id, levels, flags, tag_id,
                                 min_acceptance, grid, rules, scale, shift,
                                 payload = c(0, 0, 0), ns_prefix = "") {
  ns_bytes <- if (nzchar(ns_prefix)) as.numeric(charToRaw(ns_prefix)) else numeric(0)
  c(1, group_id, method_id, site_id, group_size, role_id, levels, flags, tag_id,
    min_acceptance, grid, rules, scale, shift, payload, length(ns_bytes), ns_bytes)
}

bt_sampler_program <- function(model, groups, sites, gaussian = NULL, orbit = NULL,
                               namespace = NULL, modules = NULL,
                               inactive_likelihood_invariant = FALSE,
                               branches = 0L, grid = c(0, 0, 0),
                               rules = 3L, min_acceptance = 0) {
  if (!inherits(model, "bt_model") || length(model$sampler_plan)) {
    .model_stop("Supply an unmarked model.")
  }
  claimed <- unlist(lapply(groups, function(x) x$nodes), use.names = FALSE)
  if (!length(claimed) || anyDuplicated(claimed) || !all(claimed %in% names(sites))) {
    .model_stop("Every sampler needs distinct declared sites.")
  }
  if (!is.null(namespace) && (!is.character(namespace) || length(namespace) != 1L || is.na(namespace) ||
      !grepl("^[A-Za-z][A-Za-z0-9._]*$", namespace) || nchar(namespace, type = "bytes") > 32L)) {
    .model_stop("Supply a valid sampler namespace prefix of at most 32 ASCII bytes.")
  }
  if (!is.null(modules) && (!is.character(modules) || !is.null(dim(modules)) ||
      anyNA(modules) || any(!grepl("^[A-Za-z][A-Za-z0-9.]*$", modules)))) {
    .model_stop("Declare JAGS modules by their package names.")
  }
  if (!is.logical(inactive_likelihood_invariant) || length(inactive_likelihood_invariant) != 1L ||
      is.na(inactive_likelihood_invariant) ||
      !is.numeric(grid) || length(grid) != 3L || any(!is.finite(grid) | grid < 0) ||
      !.draw_integer(rules, 3L) || !.law_scalar(min_acceptance) ||
      min_acceptance < 0 || min_acceptance > 1) {
    .model_stop("Invalid sampler policy.")
  }
  for (group in groups) {
    if (identical(group$method, "R2Orbit")) {
      if (!is.list(orbit) || !identical(orbit, bt_r2_orbit(model, orbit$r2, orbit$amounts, orbit$gates)) ||
          !identical(group$nodes, unname(model$bindings[c(orbit$r2, orbit$amounts)]))) {
        .model_stop("Rebuild the orbit declaration from this model.")
      }
      for (j in seq_along(orbit$gates)) {
        expected <- if (!is.na(orbit$gates[j])) unname(model$gates[[orbit$gates[j]]])
        site <- sites[[group$nodes[j + 1L]]]
        if (!identical(site$gate, expected) || length(site$active)) {
          .model_stop("Inconsistent orbit gate.")
        }
      }
    }
    if (identical(group$method, "GaussianJoint")) {
      if (!is.list(gaussian) || !is.matrix(model$data$X) ||
          !identical(gaussian$X, model$data$X[, gaussian$index, drop = FALSE]) ||
          !identical(as.numeric(gaussian$y), as.numeric(model$data$y)) ||
          !identical(group$nodes[seq_along(gaussian$ids)], gaussian$nodes)) {
        .model_stop("Invalid Gaussian sampling design.")
      }
    }
  }

  ns_prefix <- if (is.null(namespace)) "" else namespace
  fields <- as.list.environment(model, all.names = TRUE)
  added <- list()
  code <- character()
  methods <- c("GatedSlice", "FactorSlice", "CorrectedSlice", "CorrectedBlock", "GatedCorrectedBlock",
               "ScreenedFinite", "FiniteReadout", "GaussianJoint", "IndependentBiasJoint",
               "LocationBlock", "JointCluster", "LocationScale", "R2Orbit")
  roles <- c("intercept", "coefficient", "scale", "parameter", "indicator", "branch",
             "bias_slope", "weight", "innovation")
  tags <- list(
    none = 0L,
    gaussian_coef = 1L,
    gaussian_gate = 2L,
    transport_coef = 3L,
    working_scalar = 4L,
    working_block = 5L,
    working_cluster = 6L,
    orbit_root = 7L,
    orbit_amount = 8L
  )
  entries <- list()
  for (g in seq_along(groups)) {
    group <- groups[[g]]
    gauss <- identical(group$method, "GaussianJoint")
    n_gauss_coef <- if (gauss) length(gaussian$ids) else 0L
    n_gauss_gate <- if (gauss && length(gaussian$group)) max(as.integer(gaussian$group)) else 0L
    payload <- "1,1,1,1"
    if (gauss) {
      added$jointY <- as.numeric(gaussian$y)
      added$jointX <- as.numeric(gaussian$X)
      added$jointFixed <- as.numeric(gaussian$fixed_offset)
      context <- paste("jointFixed[i] +", gaussian$offset)
      code <- c(code, sprintf("for(i in 1:N){ jointOffset[i] <- %s }", context))
      payload <- "jointY[],jointX[],prec[],jointOffset[]"
      if (length(gaussian$innovations)) {
        code <- c(code, sprintf("for(i in 1:N){ jointLoading[i] <- %s }", gaussian$loading))
        payload <- sprintf("jointY[],jointX[],c(prec[],jointLoading[],%s),jointOffset[]", gaussian$membership)
      }
    }
    for (k in seq_along(group$nodes)) {
      key <- group$nodes[[k]]
      s <- sites[[key]]
      if (!identical(unname(s$node), unname(key)) || !isTRUE(group$method %in% methods) ||
          !isTRUE(s$role %in% roles) || !.law_scalar(s$scale) || s$scale <= 0) {
        .model_stop("Invalid sampler site or method.")
      }
      index <- length(entries) + 1L
      entries[[index]] <- s
      finite <- s$role %in% c("indicator", "branch")
      if (s$role == "branch") {
        if (!is.numeric(branches) || length(branches) != 1L || !is.finite(branches) ||
            branches < 2 || branches != floor(branches)) {
          .model_stop("Branch sampler requires a whole integer branch count of at least two.")
        }
      }
      levels <- if (!finite) 0L else if (s$role == "branch") as.integer(branches) else 2L
      flags <- (if (isTRUE(group$coarse)) 1L else 0L) +
               (if (identical(group$method, "FiniteReadout")) 2L else 0L) +
               (if (isTRUE(inactive_likelihood_invariant)) 4L else 0L)
      tag_id <- tags$none
      spec_payload <- c(0, 0, 0)
      if (gauss && k <= n_gauss_coef) {
        tag_id <- tags$gaussian_coef
        spec_payload <- c(gaussian$mean[k], gaussian$sd[k], gaussian$group[k])
      } else if (gauss && k <= n_gauss_coef + n_gauss_gate) {
        if (!finite) .model_stop("Invalid Gaussian indicator declaration.")
        tag_id <- tags$gaussian_gate
        spec_payload <- c(model$inclusion[[s$id]], 0, 0)
      } else if (!gauss && !is.null(s$transport)) {
        if (length(s$transport) != 3L || s$transport[2L] <= 0 || s$transport[3L] <= 0) {
          .model_stop("Invalid joint gate transport.")
        }
        tag_id <- tags$transport_coef
        spec_payload <- as.numeric(s$transport)
      } else if (identical(group$method, "R2Orbit")) {
        if (k == 1L) {
          tag_id <- tags$orbit_root
          spec_payload <- c(orbit$a, orbit$b, 0)
        } else {
          tag_id <- tags$orbit_amount
          spec_payload <- c(orbit$alpha[k - 1L], 0, 0)
        }
      }

      arguments <- payload
      if (!is.null(s$working)) {
        w <- s$working
        if (!finite || gauss || !is.character(w$predictor) || length(w$predictor) != 1L ||
            is.na(w$predictor) || !grepl("^[A-Za-z][A-Za-z0-9_]*$", w$predictor) ||
            nrow(w$X) != length(w$y) || length(w$weight) != length(w$y)) {
          .model_stop("Invalid gate chart.")
        }
        suffix <- paste0("move", index)
        rows <- seq_along(w$y)
        if (!is.null(w$blocks)) {
          tag_id <- tags$working_block
          rows <- unlist(w$blocks, use.names = FALSE)
          if (!identical(sort(as.integer(rows)), seq_along(w$y)) || any(w$weight != 1)) {
            .model_stop("Gaussian blocks must partition the observations without likelihood powers.")
          }
          if (is.matrix(w$covariance)) {
            if (length(w$blocks) != 1L || nrow(w$covariance) != length(rows)) {
              .model_stop("Invalid fixed covariance.")
            }
            added[[paste0(suffix, "Factor")]] <- c(-length(rows), t(chol(w$covariance)))
            precision <- paste0(suffix, "Factor[]")
          } else {
            if (length(w$blocks) != length(w$covariance)) .model_stop("Missing covariance declaration.")
            parts <- paste(lengths(w$blocks), w$covariance, sep = ",")
            precision <- paste0("c(", paste(parts, collapse = ","), ")")
          }
          added[[paste0(suffix, "Row")]] <- as.numeric(rows)
          code <- c(code, sprintf("for(i in 1:N){ %sOffset[i] <- %s[%sRow[i]] }", suffix, w$predictor, suffix))
          offset <- paste0(suffix, "Offset[]")
        } else {
          tag_id <- tags$working_scalar
          added[[paste0(suffix, "Weight")]] <- as.numeric(w$weight)
          variance <- if (is.null(w$se)) NULL else {
            added[[paste0(suffix, "V")]] <- as.numeric(w$se^2)
            paste0(suffix, "V[i]", if (w$spread) " + spread[i]^2")
          }
          term <- if (is.null(variance)) "prec[i]" else paste0("1 / (", variance, ")")
          code <- c(code, sprintf("for(i in 1:N){ %sPrec[i] <- %sWeight[i] * %s }", suffix, suffix, term))
          precision <- paste0(suffix, "Prec[]")
          offset <- paste0(w$predictor, "[]")
          if (!is.null(w$loading)) {
            tag_id <- tags$working_cluster
            code <- c(code, sprintf("for(i in 1:N){ %sLoading[i] <- %s }", suffix, w$loading))
            precision <- sprintf("c(%s,%sLoading[],%s)", precision, suffix, w$membership)
          }
        }
        added[[paste0(suffix, "Y")]] <- as.numeric(w$y[rows])
        added[[paste0(suffix, "X")]] <- as.numeric(w$X[rows, , drop = FALSE])
        arguments <- paste0(suffix, "Y[],", suffix, "X[],", precision, ",", offset)
      }

      settings <- .encode_sampler_spec(
        group_id = g,
        method_id = match(group$method, methods),
        site_id = index,
        group_size = length(group$nodes),
        role_id = match(s$role, roles),
        levels = levels,
        flags = flags,
        tag_id = tag_id,
        min_acceptance = min_acceptance,
        grid = grid,
        rules = rules,
        scale = s$scale,
        shift = if (is.null(s$shift)) 0 else s$shift,
        payload = spec_payload,
        ns_prefix = ns_prefix
      )
      if (any(!is.finite(settings)) || s$scale <= 0) {
        .model_stop("Invalid sampler declaration.")
      }
      param <- paste0("rmControl", index)
      active <- paste0("rmActive", index)
      added[[param]] <- as.numeric(settings)
      added[[active]] <- if (is.null(s$active)) -1 else as.numeric(s$active)
      gate <- if (is.null(s$gate)) "1" else s$gate
      code <- c(code, sprintf("rmMark[%d] ~ dbtplan(%s,%s,%s[],%s[],%s)",
                              index, key, gate, active, param, arguments))
    }
  }
  added$rmMark <- rep(1, length(entries))
  # Preserve the physical likelihood before sampler-only observations
  # and their deterministic parents are added to the fitted graph.
  if (is.null(fields$replay) && !length(model$gates)) {
    fields$replay <- list(program = model$program, data = model$data)
  }
  fields$program <- sub("}\\s*$", paste(c(code, "}"), collapse = "\n"), fields$program)
  if (length(intersect(names(added), names(fields$data)))) .model_stop("Reserved sampler data name.")
  fields$data <- c(fields$data, added)
  if (length(modules)) fields$modules <- unique(c(fields$modules, modules))
  fields$sampler_plan <- groups
  fields$sampler_sites <- entries
  bt_record("bt_model", fields)
}

.bind_samplers <- function(model, control) {
  if (!is.list(control) || !.valid_ids(names(control)) ||
      !all(names(control) %in% c("gates", "blocks", "probabilities", "orbit"))) {
    .model_stop("Specify sampler controls by name.")
  }
  for (flag in intersect(names(control), c("gates", "blocks"))) {
    if (!isTRUE(control[[flag]]) && !isFALSE(control[[flag]])) .model_stop("Use logical sampler switches.")
  }
  groups <- sites <- list()
  for (s in model$sites) {
    if (is.null(s$law)) {
      s$role <- "indicator"
      s$scale <- 1
      s$term <- s$id
    } else {
      s$role <- "coefficient"
      s$term <- model$groups[[s$id]]
      s$scale <- bt_sampler_scale(s$law)
      if (!isTRUE(control$gates)) s$active <- NULL
    }
    sites[[s$node]] <- s
  }
  add <- function(method, nodes) {
    groups[[length(groups) + 1L]] <<- list(method = method, nodes = unname(nodes), coarse = FALSE)
  }
  if (!is.null(control$probabilities)) {
    ids <- control$probabilities
    if (!is.character(ids) || !.valid_ids(ids) || !all(ids %in% names(model$gates))) {
      .model_stop("Request conditional probabilities by inclusion group.")
    }
    for (gate in model$gates[ids]) {
      if (!gate %in% names(sites)) .model_stop("This group has no direct Bernoulli site.")
      add("FiniteReadout", gate)
    }
  }
  budget <- control$orbit
  if (!is.null(budget)) {
    if (!is.list(budget) || !length(budget$amounts)) .model_stop("Supply a declared R-squared budget.")
    nodes <- unname(model$bindings[c(budget$r2, budget$amounts)])
    for (j in seq_along(budget$gates)) if (!is.na(budget$gates[j])) {
      sites[[nodes[[j + 1L]]]]$gate <- unname(model$gates[[budget$gates[j]]])
    }
    add("R2Orbit", nodes)
  }
  claimed <- unlist(lapply(groups, function(g) g$nodes), use.names = FALSE)
  remaining <- sites[setdiff(names(sites), claimed)]
  continuous <- Filter(function(s) s$role == "coefficient", remaining)
  if (isTRUE(control$blocks)) {
    blocks <- split(names(continuous), vapply(continuous, function(s) s$term, ""))
    for (nodes in blocks) if (length(nodes) > 1L) {
      add("FactorSlice", nodes)
      continuous[nodes] <- NULL
    }
  }
  if (isTRUE(control$gates)) {
    for (site in continuous) if (!is.null(site$gate)) add("GatedSlice", site$node)
  }
  if (!length(groups)) return(model)
  bt_sampler_program(model, groups, sites, orbit = budget)
}
