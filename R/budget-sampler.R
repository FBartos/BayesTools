# Declare an R-squared budget of a regression with the integrated Gaussian
# likelihood. Its total, parts, shares, coefficients, gates and optionally
# the residual SD are then sampled jointly from their conditional posterior
# given all other parameters.
#
# 'parts' holds unit-rate Gamma amounts, one per unit, or the Beta ratios of
# a stick-breaking Dirichlet partition, one fewer. A unit is a list with
#   share         the Beta fraction of its fixed half when it has two halves
#   coefficients  the standard normal coordinates of its fixed half
#   columns, map  design columns, and their coefficients in units of the
#                 residual SD per unit-length vector of the coordinates
#   gate          the gate of these coordinates
#   fixed         TRUE for a fixed half without coordinates (an excluded term)
#   random        gates of the random half, TRUE when it is always and FALSE
#                 when it is never present
#   loadings      the covariance factors that its square root scales
# 'direct' names further coefficients with their design columns, when the
# prior coordinate itself is the coefficient. 'gate_table' gives the joint
# prior probability of dependent gates in the order of expand.grid().
bt_r2_gaussian <- function(model, r2, parts, units, sd = NULL, direct = NULL, gate_table = NULL, sweeps = 1L) {
  fail <- function(message) .model_stop(message, "BayesTools_sampler_declaration_error")
  if (!inherits(model, "bt_model") || !is.environment(model) || !environmentIsLocked(model) ||
      !"btZero" %in% names(model$data)) {
    fail("Supply a compiled regression with an integrated Gaussian likelihood.")
  }
  if (!is.list(units) || !length(units) || !all(vapply(units, is.list, NA))) fail("Describe each unit of the budget.")
  if (!is.character(r2) || length(r2) != 1L || !is.character(parts) || !.valid_ids(c(r2, parts))) {
    fail("Name the R-squared coordinate and the coordinates of its partition.")
  }
  if (!.draw_integer(sweeps, 1L)) fail("Use a positive number of sweeps.")
  k <- length(units)
  nodes <- character()
  # Position in the sampler group of a coordinate with a direct prior.
  claim <- function(id, gate = NULL) {
    node <- if (is.null(gate)) model$bindings[id] else names(Filter(function(s) identical(s$id, id), model$sites))
    site <- if (length(node) == 1L && !is.na(node)) model$sites[[node]]
    if (is.null(site) || !identical(site$id, id) || !identical(site$gate, gate) || site$node %in% nodes) {
      fail(paste("Coordinate", id, "must have one direct prior."))
    }
    nodes <<- c(nodes, site$node)
    list(at = length(nodes), law = site$law)
  }
  beta <- function(id) {
    x <- claim(id)
    if (!identical(x$law$distribution, "beta") || x$law$lower != 0 || x$law$upper != 1) {
      fail(paste("Coordinate", id, "needs an untruncated Beta prior."))
    }
    c(x$law$parameters$alpha, x$law$parameters$beta)
  }
  total <- beta(r2)
  sticks <- length(parts) == k - 1L
  if (!sticks && length(parts) != k) fail("Supply one amount per unit, or one ratio fewer.")
  if (sticks) {
    shapes <- vapply(parts, beta, numeric(2))
    alpha <- if (k == 1L) 1 else unname(c(shapes[1L, ], shapes[2L, k - 1L]))
    rest <- rev(cumsum(rev(alpha)))[-1L]
    if (k > 1L && any(abs(shapes[2L, ] - rest) > 1e-10 * rest)) fail("The ratios do not form a Dirichlet partition.")
  } else {
    alpha <- vapply(parts, function(id) {
      law <- claim(id)$law
      if (!identical(law$distribution, "gamma") || law$lower != 0 || law$upper != Inf || law$parameters$rate != 1) {
        fail(paste("Allocation coordinate", id, "needs a unit-rate Gamma prior."))
      }
      law$parameters$shape
    }, 0, USE.NAMES = FALSE)
  }
  columns <- ncol(model$design$matrix)
  table_nodes <- character()
  if (!is.null(gate_table)) {
    keys <- gate_table$gates
    if (!is.character(keys) || !.valid_ids(keys) || !all(keys %in% names(model$gates)) || length(keys) > 20L ||
        !is.numeric(gate_table$probability) || length(gate_table$probability) != 2^length(keys) ||
        any(!is.finite(gate_table$probability) | gate_table$probability < 0)) fail("Invalid joint probabilities of the gates.")
    table_nodes <- unname(model$gates[keys])
  }
  plans <- lapply(seq_len(k), function(j) {
    unit <- units[[j]]
    known <- c("share", "coefficients", "columns", "map", "gate", "fixed", "random", "loadings")
    if (is.null(names(unit)) || !all(names(unit) %in% known)) fail("Unknown field of a budget unit.")
    ids <- as.character(unit$coefficients)
    q <- length(ids)
    random <- !is.null(unit$random)
    fixed <- q > 0L || isTRUE(unit$fixed)
    if (!fixed && !random) fail("A unit needs a fixed or a random half.")
    if ((fixed && random) != !is.null(unit$share)) fail("A unit with two halves needs one share.")
    at <- length(nodes) + 1L
    share <- if (is.null(unit$share)) c(1, 1) else beta(unit$share)
    gate <- unit$gate
    if (!is.null(gate) && !(q && gate %in% names(model$gates))) fail("Unknown gate of a budget unit.")
    where <- vapply(ids, function(id) {
      x <- claim(id, if (is.null(gate)) NULL else unname(model$gates[[gate]]))
      if (!identical(x$law$distribution, "normal") || any(unlist(x$law$parameters[c("mean", "sd")]) != 0:1) ||
          is.finite(x$law$lower) || is.finite(x$law$upper)) fail(paste("Coordinate", id, "needs a standard normal prior."))
      x$at
    }, 0L, USE.NAMES = FALSE)
    gate_at <- 0L
    if (!is.null(gate)) {
      nodes <<- c(nodes, unname(model$gates[[gate]]))
      gate_at <- length(nodes)
    }
    index <- as.integer(unit$columns)
    if (q && (!is.matrix(unit$map) || !identical(dim(unit$map), c(length(index), q)) || any(!is.finite(unit$map)) ||
              anyDuplicated(index) || anyNA(index) || any(index < 1L | index > columns))) {
      fail("Map the coordinates of a unit to its design columns.")
    }
    gates <- if (is.character(unit$random)) unit$random else character()
    if (random && !isTRUE(unit$random) && !isFALSE(unit$random) && !(length(gates) && all(gates %in% names(model$gates)))) {
      fail("Unknown gate of a random half.")
    }
    list(alpha = alpha[j], fixed = fixed, random = random, share = as.numeric(share),
         share_at = if (is.null(unit$share)) 0L else at, gate_at = gate_at,
         table_bit = if (is.null(gate) || is.null(gate_table)) 0L else match(gate, gate_table$gates, 0L),
         log_odds = if (is.null(gate)) 0 else stats::qlogis(model$inclusion[[gate]]),
         coordinates_at = as.integer(where), columns = if (q) index else integer(),
         map = if (q) as.numeric(unit$map) else numeric(), loadings = as.integer(unit$loadings),
         random_always = isTRUE(unit$random), random_gates = unname(as.character(model$gates[gates])))
  })
  owned <- unlist(lapply(plans, `[[`, "columns"))
  if (anyDuplicated(owned)) fail("A design column belongs to one unit.")
  if (!is.null(direct) && (!is.numeric(direct) || !.valid_ids(names(direct)) || anyDuplicated(direct) ||
                           !all(direct %in% setdiff(seq_len(columns), owned)))) {
    fail("Name each further coefficient with its design column.")
  }
  direct_at <- unlist(lapply(names(direct), function(id) c(claim(id)$at, as.integer(direct[[id]]))))
  if (!is.null(sd) && "btRows" %in% names(model$data)) fail("A binomial likelihood has no residual SD.")
  sd_at <- 0L
  sd_power <- 1
  if (!is.null(sd)) {
    # An inverse gamma or inverse chi SD is a function of its precision.
    law <- if (is.character(sd) && length(sd) == 1L) model$priors[[sd]]
    if (isTRUE(law$distribution %in% c("invgamma", "invchi")) && !sd %in% names(model$nulls)) {
      nodes <- c(nodes, .law_node(model$bindings[[sd]], law$distribution))
      sd_at <- length(nodes)
      sd_power <- if (law$distribution == "invgamma") -1 else -.5
    } else sd_at <- claim(sd)$at
  }
  # The weights of a binomial likelihood come last.
  binomial <- "btRows" %in% names(model$data)
  if (binomial) nodes <- c(nodes, "btWeight")
  list(nodes = nodes, call = list(r2 = r2, parts = parts, units = units, sd = sd, direct = direct, gate_table = gate_table, sweeps = sweeps),
       plan = list(total = as.numeric(total), sticks = sticks, sd = sd_at, sd_power = sd_power, weight = if (binomial) length(nodes) else 0L, sweeps = as.integer(sweeps),
                   direct = as.integer(direct_at), table = if (is.null(gate_table)) numeric() else as.numeric(gate_table$probability),
                   table_gates = table_nodes, units = plans))
}
