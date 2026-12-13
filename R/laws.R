# Scalar marginal laws. The factor contrast is design metadata. All evaluators
# use the same normalized parameters and effective support as the JAGS writer.

.law_error <- function(message, class = "BayesTools_invalid_law") {
  stop(errorCondition(message, class = unique(c(class, "BayesTools_invalid_law",
    "BayesTools_law_error", "BayesTools_prior_input")), call = NULL))
}

.law_number <- function(x) {
  if (length(x) != 1L || !is.finite(x)) {
    .law_error("A JAGS constant cannot be represented. Rescale the prior.")
  }
  chartr(",", ".", sprintf("%.17g", x))
}

.law_precision <- function(sd) {
  precision <- (1 / sd)^2
  if (!is.finite(precision) || precision == 0) {
    .law_error("The JAGS precision cannot be represented. Rescale the prior.")
  }
  precision
}

.law_statement <- function(node, family, args, lower = -Inf, upper = Inf) {
  values <- vapply(args, .law_number, character(1))
  text <- paste0(node, " ~ ", family, "(", paste(values, collapse = ", "), ")")
  if (is.finite(lower) || is.finite(upper)) {
    text <- paste0(text, " T(", if (is.finite(lower)) .law_number(lower), ",",
                   if (is.finite(upper)) .law_number(upper), ")")
  }
  text
}

# Parameter order is also the positional order of the stats distribution.
# Only location-scale t and inverse gamma need different evaluation maps.
.law_registry <- local({
  real_line <- function(p) c(-Inf, Inf)
  positive <- function(p) c(0, Inf)
  family <- function(fields, positive_fields, d, p, q, jags,
                     support = real_line, aliases = character()) {
    list(fields = fields, positive = positive_fields, d = d, p = p, q = q,
         jags = jags, support = support, aliases = aliases)
  }
  precision_node <- function(node, p, lo, hi) {
    .law_statement(node, "dt", c(p$location, .law_precision(p$scale), p$df), lo, hi)
  }
  list(
    normal = family(c("mean", "sd"), "sd", stats::dnorm, stats::pnorm, stats::qnorm,
      function(node, p, lo, hi) .law_statement(node, "dnorm", c(p$mean, .law_precision(p$sd)), lo, hi),
      aliases = "norm"),
    t = family(c("location", "scale", "df"), c("scale", "df"),
      function(x, location, scale, df, log) {
        stats::dt((x - location) / scale, df, log = TRUE) - log(scale)
      },
      function(x, location, scale, df, lower.tail, log.p) {
        stats::pt((x - location) / scale, df, lower.tail = lower.tail, log.p = TRUE)
      },
      function(p, location, scale, df, lower.tail, log.p) {
        location + scale * stats::qt(p, df, lower.tail = lower.tail, log.p = TRUE)
      },
      precision_node, aliases = c("student", "studentt")),
    cauchy = family(c("location", "scale"), "scale", stats::dcauchy, stats::pcauchy, stats::qcauchy,
      function(node, p, lo, hi) precision_node(node, c(p, list(df = 1)), lo, hi)),
    point = family("location", character(), NULL, NULL, NULL,
      function(node, p, lo, hi) paste0(node, " <- ", .law_number(p$location)),
      function(p) rep(p$location, 2L), aliases = "spike"),
    gamma = family(c("shape", "rate"), c("shape", "rate"), stats::dgamma, stats::pgamma, stats::qgamma,
      function(node, p, lo, hi) .law_statement(node, "dgamma", c(p$shape, p$rate), lo, hi),
      positive),
    invgamma = family(c("shape", "scale"), c("shape", "scale"),
      function(x, shape, scale, log) {
        out <- rep(-Inf, length(x))
        keep <- x > 0 & is.finite(1 / x)
        out[keep] <- stats::dgamma(1 / x[keep], shape, rate = scale, log = TRUE) - 2 * log(x[keep])
        out
      },
      function(x, shape, scale, lower.tail, log.p) {
        stats::pgamma(1 / x, shape, rate = scale, lower.tail = !lower.tail, log.p = TRUE)
      },
      function(p, shape, scale, lower.tail, log.p) {
        1 / stats::qgamma(p, shape, rate = scale, lower.tail = !lower.tail, log.p = TRUE)
      },
      function(node, p, lo, hi) {
        # X ~ InvGamma(shape, scale) iff 1/X ~ Gamma(shape, rate = scale).
        aux <- paste0("bt_recip_", node)
        left <- if (is.finite(hi)) 1 / hi else -Inf
        right <- if (is.finite(lo)) 1 / lo else Inf
        if (is.finite(lo) && !is.finite(right)) {
          .law_error("The reciprocal lower bound cannot be represented in JAGS.")
        }
        paste0(.law_statement(aux, "dgamma", c(p$shape, p$scale), left, right),
               "\n", node, " <- 1 / ", aux)
      },
      positive, aliases = "inversegamma"),
    beta = family(c("alpha", "beta"), c("alpha", "beta"), stats::dbeta, stats::pbeta, stats::qbeta,
      function(node, p, lo, hi) .law_statement(node, "dbeta", c(p$alpha, p$beta), lo, hi),
      function(p) c(0, 1)),
    uniform = family(c("lower", "upper"), character(), stats::dunif, stats::punif, stats::qunif,
      function(node, p, lo, hi) {
        # JAGS requires the effective support directly in dunif().
        .law_statement(node, "dunif", c(max(p$lower, lo), min(p$upper, hi)))
      },
      function(p) c(p$lower, p$upper), aliases = "unif"),
    exponential = family("rate", "rate", stats::dexp, stats::pexp, stats::qexp,
      function(node, p, lo, hi) .law_statement(node, "dexp", p$rate, lo, hi),
      positive, aliases = "exp"),
    lognormal = family(c("meanlog", "sdlog"), "sdlog", stats::dlnorm, stats::plnorm, stats::qlnorm,
      function(node, p, lo, hi) .law_statement(node, "dlnorm", c(p$meanlog, .law_precision(p$sdlog)), lo, hi),
      positive, aliases = "lnorm")
  )
})

.law_scalar <- function(x, finite = TRUE) {
  is.numeric(x) && !is.object(x) && is.null(dim(x)) && length(x) == 1L &&
    !is.na(x) && (!finite || is.finite(x))
}

.law_fields <- function(values, fields, name, defaults = NULL) {
  if (!is.list(values) || is.object(values) || length(values) > length(fields) ||
      (is.null(defaults) && length(values) != length(fields))) {
    .law_error(paste0("Supply '", name, "' as a list with fields ", paste(fields, collapse = ", "), "."))
  }
  keys <- names(values)
  if (is.null(keys)) keys <- fields[seq_along(values)]
  if (anyNA(keys) || anyDuplicated(keys) || !all(keys %in% fields)) {
    .law_error(paste0("Use either positional entries or unique names in '", name,
                      "'. Expected ", paste(fields, collapse = ", "), "."))
  }
  names(values) <- keys
  if (is.null(defaults)) return(values[fields])
  defaults[keys] <- values
  defaults
}

.law_parameters <- function(distribution, parameters, spec) {
  if (!is.list(parameters)) .law_error("Supply 'parameters' as a list.")
  if (distribution == "uniform") {
    keys <- names(parameters)
    if (!is.null(keys) && identical(sort(keys), c("a", "b"))) {
      parameters <- list(lower = parameters$a, upper = parameters$b)
    }
  }
  if (distribution %in% c("gamma", "exponential") && "scale" %in% names(parameters)) {
    parameters <- .law_fields(parameters, sub("^rate$", "scale", spec$fields), "parameters")
    if (!.law_scalar(parameters$scale) || parameters$scale <= 0) {
      .law_error("The 'scale' parameter must be finite and positive.")
    }
    parameters$rate <- 1 / parameters$scale
    parameters$scale <- NULL
  }
  p <- .law_fields(parameters, spec$fields, "parameters")
  for (field in names(p)) {
    if (!.law_scalar(p[[field]])) .law_error(paste0("'", field, "' must be a finite number."))
    if (field %in% spec$positive && p[[field]] <= 0) .law_error(paste0("'", field, "' must be positive."))
    p[[field]] <- as.numeric(p[[field]])
  }
  if (distribution == "uniform" && (p$lower >= p$upper || !is.finite(p$upper - p$lower))) {
    .law_error("Uniform bounds must be increasing with a finite width.")
  }
  p
}

.law_name <- function(distribution) {
  if (!is.character(distribution) || length(distribution) != 1L || is.na(distribution)) {
    .law_error("Supply one distribution name.")
  }
  gsub("[ ._-]", "", tolower(distribution))
}

.law_contrast <- function(contrast) {
  if (!is.character(contrast) || length(contrast) != 1L ||
      !contrast %in% c("meandif", "orthonormal", "treatment", "dummy", "independent")) {
    .law_error("Unknown factor contrast.")
  }
  if (contrast == "dummy") "treatment" else unname(contrast)
}

# Work on the smaller tail for differences and for inverse CDF evaluation.
.law_logdiff <- function(large, small) {
  out <- large + log(-expm1(small - large))
  out[large == small] <- -Inf
  out
}

.law_logadd <- function(a, b) {
  pmax(a, b) + log1p(exp(-abs(a - b)))
}

.law_tail <- function(spec, p, x, lower) {
  do.call(spec$p, c(list(x), unname(p), list(lower.tail = lower, log.p = TRUE)))
}

# Records contain no functions or derived probability caches. Validate the
# record at the boundary, including manual edits to a previously valid law.
.law_context <- function(law) {
  if (inherits(law, "bt_correlation")) {
    base <- .law_context(law$parameters$base)
    return(list(map = law$parameters, base = base, point = FALSE, lower = law$lower, upper = law$upper))
  }
  fields <- c("distribution", "parameters", "weight", "lower", "upper", "contrast")
  if (!inherits(law, "bt_law") || !is.list(law) || !identical(names(law), fields) ||
      !is.character(law$distribution) || length(law$distribution) != 1L ||
      !law$distribution %in% names(.law_registry)) {
    .law_error("Supply a scalar law created by prior() or prior_factor().")
  }
  spec <- .law_registry[[law$distribution]]
  if (!identical(names(law$parameters), spec$fields)) .law_error("Invalid law parameter fields.")
  p <- .law_parameters(law$distribution, law$parameters, spec)
  if (!.law_scalar(law$weight) || law$weight <= 0) .law_error("'prior_weights' must be positive and finite.")
  if (!is.null(law$contrast)) .law_contrast(law$contrast)
  lo <- law$lower
  hi <- law$upper
  support <- spec$support(p)
  point <- law$distribution == "point"
  if (!.law_scalar(lo, FALSE) || !.law_scalar(hi, FALSE) || lo < support[1L] ||
      hi > support[2L] || lo > hi || (!point && lo == hi)) {
    .law_error("The truncation must retain a nonempty interval or the declared point.")
  }
  left <- if (lo == support[1L]) -Inf else .law_tail(spec, p, lo, TRUE)
  right <- if (hi == support[2L]) -Inf else .law_tail(spec, p, hi, FALSE)
  upper_tail <- left > log(.5)
  if (upper_tail) {
    start <- .law_tail(spec, p, lo, FALSE)
    log_mass <- .law_logdiff(start, right)
  } else {
    start <- if (hi == support[2L]) 0 else .law_tail(spec, p, hi, TRUE)
    log_mass <- .law_logdiff(start, left)
  }
  if (!is.finite(log_mass) || log_mass < log(1e-8)) {
    .law_error("The truncation must retain at least 1e-8 prior probability. Check the bounds and units.",
               "BayesTools_prior_truncation_mass")
  }
  list(spec = spec, p = p, point = point, support = support, left = left, right = right,
       log_mass = log_mass, upper_tail = upper_tail, start = start, lower = lo, upper = hi)
}

prior <- function(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
                  prior_weights = 1) {
  key <- .law_name(distribution)
  names <- names(.law_registry)
  matched <- names == key | vapply(.law_registry, function(s) key %in% s$aliases, logical(1))
  if (sum(matched) != 1L) .law_error(paste0("Unknown scalar distribution '", distribution, "'."))
  distribution <- names[matched]
  spec <- .law_registry[[distribution]]
  p <- .law_parameters(distribution, parameters, spec)
  limits <- .law_fields(truncation, c("lower", "upper"), "truncation", list(lower = -Inf, upper = Inf))
  if (!all(vapply(limits, .law_scalar, logical(1), finite = FALSE))) {
    .law_error("Each truncation bound must be a number or infinity.")
  }
  support <- spec$support(p)
  result <- structure(list(distribution = distribution, parameters = p, weight = prior_weights,
                           lower = max(limits$lower, support[1L]), upper = min(limits$upper, support[2L]),
                           contrast = NULL), class = "bt_law")
  .law_context(result)
  result
}

prior_factor <- function(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
                         prior_weights = 1, contrast = "meandif") {
  # Isotropic normal coordinates and point coordinates have scalar laws.
  # A multivariate t would require a shared scale across all coordinates.
  key <- .law_name(distribution)
  if (key %in% c("mt", "mstudent", "mcauchy", "multivariatet", "multivariatestudent",
                 "multivariatecauchy")) {
    .law_error("A multivariate t factor requires a shared scale and is unavailable.")
  }
  if (key %in% c("mnorm", "mnormal", "multivariatenormal", "multivariatenorm")) key <- "normal"
  if (key %in% c("mspike", "mpoint")) key <- "point"
  law <- prior(key, parameters, truncation, prior_weights)
  law$contrast <- .law_contrast(contrast)
  law
}

bt_law_jags <- function(law, node) {
  ctx <- .law_context(law)
  key <- "[[:alpha:]][[:alnum:]_.]*"
  index <- paste0("(", key, "|[1-9][0-9]*)")
  pattern <- paste0("^", key, "(\\[", index, "(, *", index, ")*\\])?$")
  if (!is.character(node) || length(node) != 1L || is.na(node) || !grepl(pattern, node)) {
    .law_error("Supply one JAGS node name with optional indices.")
  }
  if (!is.null(ctx$map)) {
    if (grepl("[", node, fixed = TRUE)) .law_error("Use a scalar correlation node.")
    z <- paste0(node, "Primitive")
    scale <- ctx$map$minimum
    expression <- if (ctx$map$link == "fisher_z") sprintf("tanh(%s)", z) else
      sprintf("(%s) + %s * ilogit(%s)", .law_number(scale), .law_number(1-scale), z)
    return(paste0(bt_law_jags(ctx$map$base, z), "\n", node, " <- ", expression))
  }
  lo <- if (law$lower == ctx$support[1L]) -Inf else law$lower
  hi <- if (law$upper == ctx$support[2L]) Inf else law$upper
  ctx$spec$jags(node, ctx$p, lo, hi)
}

.law_values <- function(x) {
  if (!is.numeric(x) || is.object(x) || anyNA(x)) {
    .law_error("Law evaluation requires numeric values without missing entries.")
  }
  invisible(NULL)
}

bt_log_density <- function(law, x) {
  .law_log_density(.law_context(law), x)
}

.law_log_density <- function(ctx, x) {
  .law_values(x)
  if (ctx$point) return(ifelse(x == ctx$lower, 0, -Inf))
  keep <- x >= ctx$lower & x <= ctx$upper & is.finite(x)
  out <- rep(-Inf, length(x))
  if (any(keep)) {
    if (!is.null(ctx$map)) {
      ok <- keep & x > ctx$map$minimum & x < 1
      z <- .correlation_inverse(ctx$map, x[ok])
      jac <- if (ctx$map$link == "fisher_z") -log1p(-x[ok]^2) else
        log(1-ctx$map$minimum) - log(x[ok]-ctx$map$minimum) - log1p(-x[ok])
      out[ok] <- .law_log_density(ctx$base, z) + jac
      return(out)
    }
    out[keep] <- do.call(ctx$spec$d, c(list(x[keep]), unname(ctx$p), list(log = TRUE))) - ctx$log_mass
    if (anyNA(out)) .law_error("The log density cannot be represented. Check the prior scale.")
  }
  out
}

bt_cdf <- function(law, x) {
  ctx <- .law_context(law)
  .law_values(x)
  out <- as.numeric(x >= law$upper)
  keep <- x > law$lower & x < law$upper
  if (any(keep)) {
    if (!is.null(ctx$map)) {
      out[keep] <- bt_cdf(ctx$map$base, .correlation_inverse(ctx$map, x[keep]))
      return(out)
    }
    log_prob <- .law_tail(ctx$spec, ctx$p, x[keep], !ctx$upper_tail)
    mass <- if (ctx$upper_tail) .law_logdiff(ctx$start, log_prob) else .law_logdiff(log_prob, ctx$left)
    out[keep] <- exp(mass - ctx$log_mass)
    if (anyNA(out) || any(out > 1)) .law_error("The conditional CDF cannot be resolved. Check the prior scale.")
  }
  out
}

bt_quantile <- function(law, p) {
  ctx <- .law_context(law)
  .law_values(p)
  if (any(p < 0 | p > 1)) .law_error("Quantile probabilities must be in [0, 1].")
  if (!is.null(ctx$map)) return(.correlation_forward(ctx$map, bt_quantile(ctx$map$base, p)))
  out <- rep(law$lower, length(p))
  if (ctx$point) return(out)
  out[p == 1] <- law$upper
  keep <- which(p > 0 & p < 1)
  if (length(keep)) {
    left <- .law_logadd(ctx$left, log(p[keep]) + ctx$log_mass)
    right <- .law_logadd(ctx$right, log1p(-p[keep]) + ctx$log_mass)
    for (lower in c(TRUE, FALSE)) {
      selected <- (left <= right) == lower
      if (!any(selected)) next
      prob <- if (lower) left[selected] else right[selected]
      out[keep[selected]] <- do.call(ctx$spec$q,
        c(list(prob), unname(ctx$p), list(lower.tail = lower, log.p = TRUE)))
    }
    if (any(!is.finite(out[keep])) || any(out < law$lower | out > law$upper)) {
      .law_error("A requested quantile cannot be represented on the prior support. Check the units.")
    }
  }
  out
}

bt_rng <- function(law, n) {
  if (!.law_scalar(n) || n < 0 || n > .Machine$integer.max || n != floor(n)) {
    .law_error("'n' must be a nonnegative integer.")
  }
  if (inherits(law, "bt_law") && identical(law$distribution, "point")) {
    .law_context(law)
    return(rep(law$lower, n))
  }
  bt_quantile(law, stats::runif(n))
}

# Coordinates exposed to samples, likelihoods, tests and bridges are always
# correlations. Only the JAGS prior primitive lives on the transformed scale.
.correlation_forward <- function(map, z) {
  if (map$link == "fisher_z") tanh(z) else map$minimum + (1 - map$minimum) * stats::plogis(z)
}
.correlation_inverse <- function(map, rho) {
  if (map$link == "fisher_z") atanh(rho) else stats::qlogis((rho - map$minimum) / (1 - map$minimum))
}
.correlation_law <- function(base, link, minimum) {
  .law_context(base)
  if (!link %in% c("fisher_z","logit")) .law_error("Unknown correlation scale.")
  map <- list(base = base, link = link, minimum = minimum)
  limits <- .correlation_forward(map, c(base$lower, base$upper))
  if (limits[1L] < minimum || limits[2L] > 1) {
    .law_error("The declared correlation prior exceeds admissible values. Use a bounded law or logit scale.")
  }
  if (base$distribution == "point") return(prior("point", list(limits[1L]), prior_weights = base$weight))
  if (limits[1L] >= limits[2L]) .law_error("The correlation prior saturates its scale.")
  structure(list(distribution = link, parameters = map, weight = base$weight, lower = limits[1L],
                 upper = limits[2L], contrast = NULL), class = c("bt_correlation","bt_law"))
}
