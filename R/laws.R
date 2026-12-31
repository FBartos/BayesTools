# Scalar marginal laws. The factor contrast is design metadata. All evaluators
# use the same normalized parameters and effective support as the JAGS writer.

.law_error <- function(message, class = "BayesTools_invalid_law") {
  stop(errorCondition(message, class = unique(c(class, "BayesTools_invalid_law",
    "BayesTools_law_error", "BayesTools_prior_input", "bt_error")), call = NULL))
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

# For a nonlocal prior, X - location is an independent fair sign times
# a transformed unit-rate Gamma draw G. The same transform determines
# the density Jacobian, tail probabilities and JAGS truncation interval.
.moment_inputs <- function(parameters, inverse) {
  if (!is.list(parameters) || is.object(parameters)) .law_error("Supply 'parameters' as a list.")
  positional <- if (inverse) c("mode", "df") else "mode"
  if (is.null(names(parameters))) {
    parameters <- .law_fields(parameters, positional, "parameters")
  }
  keys <- names(parameters)
  if (inverse) keys[keys == "nu"] <- "df"
  allowed <- c(positional, "tau", "order", "location")
  if (anyNA(keys) || anyDuplicated(keys) || !all(keys %in% allowed) ||
      sum(keys %in% c("mode", "tau")) != 1L || (inverse && !"df" %in% keys) ||
      !all(vapply(parameters, .law_scalar, logical(1)))) {
    .law_error("Specify one finite mode or tau, optional order and location, and df for an inverse moment.")
  }
  names(parameters) <- keys
  if (is.null(parameters$order)) parameters$order <- 1
  if (is.null(parameters$location)) parameters$location <- 0
  if (parameters$order < 1 || (inverse && parameters$df <= 0)) .law_error("Use positive order and df.")
  if (!is.null(parameters$mode)) {
    r <- parameters$order
    factor <- if (inverse) ((parameters$df + 1)/(2*r))^(1/r) else 1/(2*r)
    parameters$tau <- parameters$mode^2 * factor
    parameters$mode <- NULL
  }
  parameters
}

.moment_shape <- function(order, df) if (is.null(df)) order + .5 else df / (2*order)
.moment_log_gamma <- function(distance, tau, order, df) {
  if (is.null(df)) 2*log(distance) - log(tau) - log(2) else order * (log(tau) - 2*log(distance))
}

.moment_density <- function(x, location, tau, order, df = NULL, log) {
  result <- rep(-Inf, length(x))
  active <- x != location
  distance <- abs(x[active] - location)
  log_g <- .moment_log_gamma(distance, tau, order, df)
  shape <- .moment_shape(order, df)
  multiplier <- if (is.null(df)) 1 else order
  result[active] <- log(multiplier) + shape * log_g - exp(log_g) - lgamma(shape) - log(distance)
  result
}

.moment_cdf <- function(x, location, tau, order, df = NULL, lower.tail, log.p) {
  g <- exp(.moment_log_gamma(abs(x-location), tau, order, df))
  small <- stats::pgamma(g, .moment_shape(order, df), lower.tail = !is.null(df), log.p = TRUE) - log(2)
  ifelse((x <= location) == lower.tail, small, log1p(-exp(small)))
}

.moment_quantile <- function(p, location, tau, order, df = NULL, lower.tail, log.p) {
  # The scalar quantile evaluator supplies log probabilities on the smaller side.
  if (any(p > -log(2))) .law_error("A nonlocal quantile is unresolved at the center.")
  g <- stats::qgamma(p + log(2), .moment_shape(order, df), lower.tail = !is.null(df), log.p = TRUE)
  radius <- if (is.null(df)) sqrt(tau) * sqrt(2*g) else sqrt(tau) * g^(-1/(2*order))
  if (lower.tail) location - radius else location + radius
}

.moment_jags <- function(node, p, lo, hi) {
  location <- p$location
  shape <- .moment_shape(p$order, p$df)
  inverse <- !is.null(p$df)
  interval <- function(distance) {
    bounds <- exp(.moment_log_gamma(distance, p$tau, p$order, p$df))
    if (any(is.finite(distance) & distance > 0 & (!is.finite(bounds) | bounds == 0))) {
      .law_error("The Gamma bounds for a moment prior cannot be represented. Rescale the prior.")
    }
    sort(bounds)
  }
  block <- function(bounds, id) {
    lower <- if (bounds[1L] == 0) -Inf else bounds[1L]
    .law_statement(id, "dgamma", c(shape, 1), lower, bounds[2L])
  }
  radius <- function(id) {
    power <- if (inverse) -1 / (2*p$order) else .5
    scale <- sqrt(p$tau) * if (inverse) 1 else sqrt(2)
    sprintf("(%s * pow(%s, %s))", .law_number(scale), id, .law_number(power))
  }
  left <- if (lo < location) interval(c(max(0, location-hi), location-lo))
  right <- if (hi > location) interval(c(max(0, lo-location), hi-location))
  g <- paste0("bt_radius_", node)
  sign <- paste0("bt_sign_", node)
  if (is.null(left) || is.null(right)) {
    positive <- is.null(left)
    code <- block(if (positive) right else left, g)
    offset <- paste(if (positive) "+" else "-", radius(g))
  } else if (identical(left, right)) {
    code <- c(block(right, g), .law_statement(sign, "dbern", .5))
    offset <- sprintf("+ (2 * %s - 1) * %s", sign, radius(g))
  } else {
    # Truncation crosses the center. Each sign has its own retained
    # probability and conditional radius, with the unused radius integrated out.
    mass <- function(bounds) {
      if (inverse) stats::pgamma(bounds[1L], shape, lower.tail = FALSE) else stats::pgamma(bounds[2L], shape)
    }
    prob <- mass(right) / (mass(left) + mass(right))
    if (!is.finite(prob) || prob <= 0 || prob >= 1) .law_error("Cannot resolve both moment-prior tails.")
    negative <- paste0("bt_negative_", node)
    code <- c(block(right, g), block(left, negative), .law_statement(sign, "dbern", prob))
    offset <- sprintf("+ %s * %s - (1 - %s) * %s", sign, radius(g), sign, radius(negative))
  }
  paste(c(code, paste(node, "<-", .law_number(location), offset)), collapse = "\n")
}

# Parameter order is also the positional order of the density evaluator.
.law_registry <- local({
  real_line <- function(p) c(-Inf, Inf)
  positive <- function(p) c(0, Inf)
  family <- function(fields, positive_fields, d, p, q, jags,
                     support = real_line, aliases = character(), direct = TRUE) {
    list(fields = fields, positive = positive_fields, d = d, p = p, q = q,
         jags = jags, support = support, aliases = aliases, direct = direct)
  }
  # A density with an infinite integral has no probabilities or quantiles.
  # Its distribution in the BayesTools JAGS module takes a constant factor.
  improper <- function(d, distribution, support = real_line) {
    family(character(), character(), d, NULL, NULL, function(node, p, lo, hi) paste0(node, " ~ ", distribution, "(1)"), support)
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
    laplace = family(c("location", "scale"), "scale",
      function(x, location, scale, log) -log(2) - log(scale) - abs(x - location) / scale,
      function(x, location, scale, lower.tail, log.p) {
        z <- (x - location) / scale
        if (!lower.tail) z <- -z
        small <- -log(2) - abs(z)
        ifelse(z <= 0, small, log1p(-exp(small)))
      },
      function(p, location, scale, lower.tail, log.p) {
        z <- ifelse(p <= -log(2), log(2) + p, -log(2) - log(-expm1(p)))
        location + scale * if (lower.tail) z else -z
      },
      function(node, p, lo, hi) .law_statement(node, "ddexp", c(p$location, 1/p$scale), lo, hi),
      aliases = "doubleexponential"),
    cauchy = family(c("location", "scale"), "scale", stats::dcauchy, stats::pcauchy, stats::qcauchy,
      function(node, p, lo, hi) precision_node(node, c(p, list(df = 1)), lo, hi)),
    moment = family(c("location", "tau", "order"), c("tau", "order"),
      .moment_density, .moment_cdf, .moment_quantile, .moment_jags, aliases = "pmom", direct=FALSE),
    invmoment = family(c("location", "tau", "order", "df"), c("tau", "order", "df"),
      .moment_density, .moment_cdf, .moment_quantile, .moment_jags,
      aliases = c("inversemoment", "pimom"), direct=FALSE),
    point = family("location", character(), NULL, NULL, NULL,
      function(node, p, lo, hi) paste0(node, " <- ", .law_number(p$location)),
      function(p) rep(p$location, 2L), aliases = "spike", direct=FALSE),
    gamma = family(c("shape", "rate"), c("shape", "rate"), stats::dgamma, stats::pgamma, stats::qgamma,
      function(node, p, lo, hi) .law_statement(node, "dgamma", c(p$shape, p$rate), lo, hi),
      positive),
    invchi = family(c("scale", "df"), c("scale", "df"),
      function(x, scale, df, log) {
        result <- rep(-Inf, length(x))
        ok <- x > 0
        result[ok] <- stats::dgamma(1/x[ok]^2, df/2, rate = df * scale^2 / 2, log = TRUE) +
          log(2) - 3 * log(x[ok])
        result
      },
      function(x, scale, df, lower.tail, log.p) {
        stats::pgamma(1/x^2, df/2, rate = df * scale^2 / 2, lower.tail = !lower.tail, log.p = TRUE)
      },
      function(p, scale, df, lower.tail, log.p) {
        1 / sqrt(stats::qgamma(p, df/2, rate = df * scale^2 / 2, lower.tail = !lower.tail, log.p = TRUE))
      },
      function(node, p, lo, hi) {
        precision <- .law_node(node,"invchi")
        left <- if (is.finite(hi)) 1 / hi^2 else -Inf
        right <- if (is.finite(lo)) 1 / lo^2 else Inf
        paste0(.law_statement(precision, "dgamma", c(p$df/2, p$df * p$scale^2 / 2), left, right),
               "\n", node, " <- 1 / sqrt(", precision, ")")
      }, positive, direct=FALSE),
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
        aux <- .law_node(node,"invgamma")
        left <- if (is.finite(hi)) 1 / hi else -Inf
        right <- if (is.finite(lo)) 1 / lo else Inf
        if (is.finite(lo) && !is.finite(right)) {
          .law_error("The reciprocal lower bound cannot be represented in JAGS.")
        }
        paste0(.law_statement(aux, "dgamma", c(p$shape, p$scale), left, right),
               "\n", node, " <- 1 / ", aux)
      },
      positive, aliases = "inversegamma", direct=FALSE),
    # X/scale is the odds of a Beta variable and alpha/beta times an F one.
    betaprime = family(c("alpha", "beta", "scale"), c("alpha", "beta", "scale"),
      function(x, alpha, beta, scale, log) {
        x <- x / scale
        ifelse(x > 0 | alpha < 1, (alpha - 1) * log(x), ifelse(alpha == 1, 0, -Inf)) - (alpha + beta) * log1p(x) - lbeta(alpha, beta) - log(scale)
      },
      function(x, alpha, beta, scale, lower.tail, log.p) {
        ifelse(x < scale, stats::pbeta(x / (scale + x), alpha, beta, lower.tail = lower.tail, log.p = TRUE),
               stats::pbeta(scale / (scale + x), beta, alpha, lower.tail = !lower.tail, log.p = TRUE))
      },
      function(p, alpha, beta, scale, lower.tail, log.p) {
        near <- stats::qbeta(p, alpha, beta, lower.tail = lower.tail, log.p = TRUE)
        far <- stats::qbeta(p, beta, alpha, lower.tail = !lower.tail, log.p = TRUE)
        scale * ifelse(near < .5, near / (1 - near), (1 - far) / far)
      },
      function(node, p, lo, hi) {
        ratio <- .law_node(node, "betaprime")
        unit <- p$scale * p$alpha / p$beta
        paste0(.law_statement(ratio, "df", c(2 * p$alpha, 2 * p$beta), lo / unit, hi / unit),
               "\n", node, " <- ", .law_number(unit), " * ", ratio)
      },
      positive, direct=FALSE),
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
      positive, aliases = "lnorm"),
    flat = improper(function(x, log) numeric(length(x)), "dbtflat"),
    reciprocal = improper(function(x, log) -log(x), "dbtreciprocal", positive),
    gammashape = improper(function(x, log) .5 * .log_gamma_shape_information(x), "dbtgammashape", positive)
  )
})

# The logarithm of trigamma(x) - 1/x, the information about the shape of a
# gamma variable with a known mean. The two terms cancel for a large shape.
.log_gamma_shape_information <- function(x) {
  ifelse(x > 50, -log(2) - 2 * log(x) + log1p((1 / 3 - (1 / 15 - 1 / (21 * x^2)) / x^2) / x),
         ifelse(x < 1e-8, -2 * log(x), log(trigamma(x) - 1 / x)))
}

.law_improper <- function(law) {
  if (!inherits(law, c("bt_law", "bt_mixture"))) return(FALSE)
  if (inherits(law, "bt_mixture")) return(any(vapply(law$laws, .law_improper, NA)))
  !inherits(law, c("structured_law", "bt_correlation", "bt_dirichlet")) &&
    isTRUE(law$distribution %in% names(.law_registry)) && law$distribution != "point" && is.null(.law_registry[[law$distribution]]$p)
}
.improper_error <- function(message) .law_error(message, "BayesTools_prior_improper")
.require_proper <- function(law, use) {
  if (.law_improper(law)) .improper_error(paste0("A prior of prior_jeffreys() is improper and cannot be ", use, ". Use a proper prior."))
}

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
  if (distribution %in% c("moment", "invmoment") &&
      (p$order != floor(p$order) || p$order > .Machine$integer.max || .moment_shape(p$order, p$df) <= 0)) {
    .law_error("Use positive integer order and a representable Gamma shape for a moment prior.")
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
  largest <- pmax(a,b)
  both <- is.finite(largest)
  if (any(both)) largest[both] <- largest[both] + log1p(exp(-abs(a-b)[both]))
  largest
}

.law_tail <- function(spec, p, x, lower) {
  if (is.null(spec$p)) .improper_error("A prior of prior_jeffreys() is improper. It has no probabilities, quantiles or random draws.")
  do.call(spec$p, c(list(x), unname(p), list(lower.tail = lower, log.p = TRUE)))
}

# Records contain no functions or derived probability caches. Validate the
# record at the boundary, including manual edits to a previously valid law.
.law_context <- function(law) {
  if (inherits(law, "bt_dirichlet")) .law_error("Bind a Dirichlet declaration to a simplex allocation.")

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
  if (!point && is.null(spec$p) && (lo != support[1L] || hi != support[2L])) {
    .improper_error("A prior of prior_jeffreys() cannot be truncated. Use a uniform or another proper prior with these limits.")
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
  if (key == "dirichlet") {
    alpha <- .law_fields(parameters, "alpha", "parameters")$alpha
    if (!is.numeric(alpha) || !length(alpha) || !is.null(dim(alpha)) ||
        any(!is.finite(alpha) | alpha <= 0) || !is.finite(sum(alpha)) ||
        (!is.null(names(alpha)) && !.valid_ids(names(alpha)))) {
      .law_error("Dirichlet concentrations must be finite positive numbers with distinct optional names.")
    }
    limits <- .law_fields(truncation, c("lower", "upper"), "truncation", list(lower = -Inf, upper = Inf))
    if (!identical(unname(limits), list(-Inf, Inf)) || !.law_scalar(prior_weights) || prior_weights <= 0) {
      .law_error("Dirichlet allocations require untruncated support and a positive weight.")
    }
    return(structure(list(distribution = key, parameters = list(alpha = alpha), weight = prior_weights,
                          lower = 0, upper = 1, contrast = NULL), class = c("bt_dirichlet", "bt_law")))
  }
  names <- names(.law_registry)
  matched <- names == key | vapply(.law_registry, function(s) key %in% s$aliases, logical(1))
  if (sum(matched) != 1L) .law_error(paste0("Unknown scalar distribution '", distribution, "'."))
  distribution <- names[matched]
  spec <- .law_registry[[distribution]]
  if (distribution %in% c("moment", "invmoment")) {
    parameters <- .moment_inputs(parameters, distribution == "invmoment")
  }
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

# The Jeffreys prior of one parameter given the others
prior_jeffreys <- function(type = c("location", "scale", "gamma_shape")) {
  if (missing(type)) .law_error("Name the kind of the parameter, \"location\", \"scale\" or \"gamma_shape\".")
  if (!is.character(type) || length(type) != 1L || !type %in% c("location", "scale", "gamma_shape")) {
    .law_error("Use the Jeffreys prior of a \"location\", a \"scale\" or a \"gamma_shape\".")
  }
  prior(switch(type, location = "flat", scale = "reciprocal", gamma_shape = "gammashape"), list())
}

prior_factor <- function(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
                         prior_weights = 1, contrast = "meandif") {
  # A centered Student vector is conditionally isotropic Gaussian.
  # The entire term shares one inverse-chi scale, including interactions.
  key <- .law_name(distribution)
  contrast <- .law_contrast(contrast)
  cauchy <- key %in% c("mcauchy", "multivariatecauchy")
  joint <- cauchy || key %in% c("mt", "mstudent", "multivariatet", "multivariatestudent")
  if (joint) {
    if (!contrast %in% c("orthonormal", "meandif")) {
      .law_error("Multivariate factor priors require orthonormal or meandif contrasts.")
    }
    law <- prior(if (cauchy) "cauchy" else "t", parameters, truncation, prior_weights)
    p <- law$parameters
    if (p$location != 0 || is.finite(law$lower) || is.finite(law$upper)) {
      .law_error("Centered Student terms require zero location and no truncation.")
    }
    df <- if (cauchy) 1 else p$df
    factor <- prior_regularized("ridge", prior("invchi", list(p$scale, df)), contrast = contrast)
    factor$weight <- prior_weights
    factor$factor_law <- prior("t", list(0, p$scale, df), prior_weights = prior_weights)
    return(factor)
  }
  if (key %in% c("mnorm", "mnormal", "multivariatenormal", "multivariatenorm")) key <- "normal"
  if (key %in% c("mspike", "mpoint")) key <- "point"
  law <- prior(key, parameters, truncation, prior_weights)
  if (contrast %in% c("orthonormal", "meandif")) {
    if (law$distribution != "flat" && (!law$distribution %in% c("normal", "point") || law$parameters[[1L]] != 0) ||
        (law$distribution == "normal" && (law$lower != -Inf || law$upper != Inf))) {
      .law_error("Centered factors require an untruncated zero-centered joint law or a zero point.")
    }
  }
  law$contrast <- contrast
  law
}

.correlation_primitive <- function(node) paste0(node, "Primitive")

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
    z <- .correlation_primitive(node)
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
  if (inherits(law, "budget_law")) return(log(drop(unname(.budget_law_evaluate(law, x, "density")))))
  if (inherits(law,"bt_mixture")) {
    if (any(vapply(law$laws,function(x) x$distribution=="point",logical(1)))) {
      .law_error("Resolve the component of a mixed discrete and continuous prior before requesting a density.")
    }
    parts <- Map(function(child,w) log(w)+bt_log_density(child,x), law$laws,law$probability)
    return(Reduce(.law_logadd,parts))
  }
  .law_log_density(.law_context(law), x)
}

.law_log_density <- function(ctx, x) {
  .law_values(x)
  if (ctx$point) return(ifelse(x == ctx$lower, 0, -Inf))
  keep <- x >= ctx$lower & x <= ctx$upper & is.finite(x)
  out <- rep(-Inf, length(x))
  if (any(keep)) {
    if (!is.null(ctx$map)) {
      # A finite Fisher transform at a structural endpoint such as
      # CAR rho = 0 retains the one-sided density at that endpoint.
      lower <- if (ctx$map$link == "fisher_z") -1 else ctx$map$minimum
      ok <- keep & x > lower & x < 1
      if (any(ok)) {
        xk <- x[ok]
        z <- .correlation_inverse(ctx$map, xk)
        # Recognize exact declared finite endpoints and keep strictly interior
        # points within [base$lower, base$upper] against libm forward/inverse rounding.
        at_lo <- is.finite(ctx$map$base$lower) & xk == ctx$lower
        if (any(at_lo)) z[at_lo] <- ctx$map$base$lower
        at_hi <- is.finite(ctx$map$base$upper) & xk == ctx$upper
        if (any(at_hi)) z[at_hi] <- ctx$map$base$upper
        z <- pmin(ctx$map$base$upper, pmax(ctx$map$base$lower, z))
        jac <- if (ctx$map$link == "fisher_z") {
          -log1p(-xk^2)
        } else if (ctx$map$minimum == -1) {
          j <- numeric(length(xk))
          mid <- abs(xk) < 0.5
          if (any(mid)) j[mid] <- log(2) - log1p(-xk[mid]^2)
          if (any(!mid)) j[!mid] <- log(2) - log(1 + xk[!mid]) - log1p(-xk[!mid])
          j
        } else {
          log(1 - ctx$map$minimum) - log(xk - ctx$map$minimum) - log1p(-xk)
        }
        out[ok] <- .law_log_density(ctx$base, z) + jac
      }
      return(out)
    }
    out[keep] <- do.call(ctx$spec$d, c(list(x[keep]), unname(ctx$p), list(log = TRUE))) - ctx$log_mass
    if (anyNA(out)) .law_error("The log density cannot be represented. Check the prior scale.")
  }
  out
}

bt_cdf <- function(law, x) {
  if (inherits(law, "budget_law")) return(drop(unname(.budget_law_evaluate(law, x, "below"))))
  if (inherits(law, "bt_mixture")) return(.mixture_cdf_eval(law, x))
  .require_proper(law, "used for a probability")
  ctx <- .law_context(law)
  .law_values(x)
  out <- as.numeric(x >= law$upper)
  keep <- x > law$lower & x < law$upper
  if (any(keep)) {
    if (!is.null(ctx$map)) {
      z <- .correlation_inverse(ctx$map, x[keep])
      z <- pmin(ctx$map$base$upper, pmax(ctx$map$base$lower, z))
      out[keep] <- bt_cdf(ctx$map$base, z)
      return(out)
    }
    log_prob <- .law_tail(ctx$spec, ctx$p, x[keep], !ctx$upper_tail)
    mass <- if (ctx$upper_tail) .law_logdiff(ctx$start, log_prob) else .law_logdiff(log_prob, ctx$left)
    out[keep] <- exp(mass - ctx$log_mass)
    if (law$distribution %in% c("moment", "invmoment") && ctx$left == ctx$right) {
      out[x == ctx$p$location] <- .5
    }
    if (anyNA(out) || any(out > 1)) .law_error("The conditional CDF cannot be resolved. Check the prior scale.")
  }
  out
}

.law_log_tails <- function(law, x) {
  ctx <- .law_context(law)
  .law_values(x)
  n <- length(x)
  if (ctx$point) {
    at_or_above <- x >= ctx$lower
    return(list(
      log_lower = ifelse(at_or_above, 0, -Inf),
      log_upper = ifelse(at_or_above, -Inf, 0)
    ))
  }
  log_lo <- rep(-Inf, n)
  log_hi <- rep(-Inf, n)
  log_lo[x >= law$upper] <- 0
  log_hi[x <= law$lower] <- 0
  keep <- x > law$lower & x < law$upper
  if (any(keep)) {
    if (!is.null(ctx$map)) {
      z <- .correlation_inverse(ctx$map, x[keep])
      z <- pmin(ctx$map$base$upper, pmax(ctx$map$base$lower, z))
      mapped <- .law_log_tails(ctx$map$base, z)
      log_lo[keep] <- mapped$log_lower
      log_hi[keep] <- mapped$log_upper
      return(list(log_lower = log_lo, log_upper = log_hi))
    }
    xk <- x[keep]
    lp_lo <- .law_tail(ctx$spec, ctx$p, xk, TRUE)
    lp_hi <- .law_tail(ctx$spec, ctx$p, xk, FALSE)
    s_lo <- if (law$lower == ctx$support[1L]) 0 else .law_tail(ctx$spec, ctx$p, law$lower, FALSE)
    f_hi <- if (law$upper == ctx$support[2L]) 0 else .law_tail(ctx$spec, ctx$p, law$upper, TRUE)
    left_half <- lp_lo <= log(.5)
    num_lo <- numeric(length(xk))
    num_hi <- numeric(length(xk))
    if (any(left_half)) {
      num_lo[left_half] <- .law_logdiff(lp_lo[left_half], ctx$left)
      num_hi[left_half] <- .law_logdiff(f_hi, lp_lo[left_half])
    }
    if (any(!left_half)) {
      num_lo[!left_half] <- .law_logdiff(s_lo, lp_hi[!left_half])
      num_hi[!left_half] <- .law_logdiff(lp_hi[!left_half], ctx$right)
    }
    lo_val <- pmin(0, num_lo - ctx$log_mass)
    hi_val <- pmin(0, num_hi - ctx$log_mass)
    if (law$distribution %in% c("moment", "invmoment") && ctx$left == ctx$right) {
      center <- xk == ctx$p$location
      lo_val[center] <- log(.5)
      hi_val[center] <- log(.5)
    }
    if (anyNA(lo_val) || anyNA(hi_val)) {
      .law_error("The conditional log tail probability cannot be resolved. Check the prior scale.")
    }
    log_lo[keep] <- lo_val
    log_hi[keep] <- hi_val
  }
  list(log_lower = log_lo, log_upper = log_hi)
}

# Whether a law is normal or bounded in all of its components
bt_light_tails <- function(law) {
  if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, bt_light_tails, NA)))
  if (inherits(law, "budget_law")) return(bt_light_tails(law$budget$total))
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized")) return(law$family == "ridge" && is.numeric(law$scale))
    parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
    return(identical(law$distribution, "ordered") && all(vapply(parts, bt_light_tails, NA)))
  }
  law$distribution %in% c("point", "normal") || (is.finite(law$lower) && is.finite(law$upper))
}

# The power of a small value e in the prior probability of a distance below e
# from zero, infinite if the density vanishes faster than any power or zero is
# outside of the support
bt_zero_order <- function(law) {
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, bt_zero_order, 0)))
  if (inherits(law, "budget_law")) return(.budget_zero_order(law))
  if (inherits(law, "structured_law")) return(Inf)
  if (.law_improper(law)) return(0)
  if (law$lower > 0 || law$upper < 0) return(Inf)
  if (law$lower < 0) return(1)
  switch(law$distribution,
    gamma = law$parameters$shape,
    beta = , betaprime = law$parameters$alpha,
    exponential = , uniform = , normal = , t = , cauchy = 1,
    lognormal = , invgamma = , invchi = , invmoment = Inf,
    moment = if (law$parameters$location == 0) 2 * law$parameters$order + 1 else 1,
    if (is.finite(bt_log_density(law, 0))) 1 else Inf
  )
}

# The order below which the absolute moments of a law are finite, on both sides
# or on the negative or positive 'side' only. The coordinates of a divided total
# have its tails.
bt_tail_index <- function(law, side = 0) {
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, bt_tail_index, 0, side = side)))
  if ((side < 0 && law$lower > -Inf) || (side > 0 && law$upper < Inf)) return(Inf)
  if (inherits(law, "budget_law")) return(bt_tail_index(law$budget$total))
  if (inherits(law, "structured_law")) return(if (bt_light_tails(law)) Inf else 0)
  .law_context(law)
  if (.law_improper(law)) return(0)
  heavy <- law$distribution %in% c("t", "cauchy", "invchi", "invgamma", "betaprime", "invmoment")
  if (!heavy || (law$upper < Inf && (law$lower > -Inf))) return(Inf)
  p <- law$parameters
  switch(law$distribution, cauchy = 1, invgamma = p$shape, betaprime = p$beta, p$df)
}

bt_quantile <- function(law, p) {
  if (inherits(law, "budget_law")) return(.budget_law_quantile(law, p))
  if (inherits(law,"bt_mixture")) return(.mixture_quantile(law,p))
  ctx <- .law_context(law)
  .law_values(p)
  if (any(p < 0 | p > 1)) .law_error("Quantile probabilities must be in [0, 1].")
  if (!is.null(ctx$map)) return(.correlation_forward(ctx$map, bt_quantile(ctx$map$base, p)))
  if (is.null(ctx$spec$p) && !ctx$point) .law_tail(ctx$spec, ctx$p, 0, TRUE)
  out <- rep(law$lower, length(p))
  if (ctx$point) return(out)
  out[p == 1] <- law$upper
  keep <- which(p > 0 & p < 1)
  if (length(keep) && law$distribution %in% c("moment", "invmoment") &&
      law$lower < ctx$p$location && ctx$p$location < law$upper) {
    # The density vanishes at the center. A rounding error in the inverse
    # probability can move a symmetric inverse-moment median by a large amount.
    center <- if (ctx$left == ctx$right) .5 else exp(.law_logdiff(-log(2), ctx$left) - ctx$log_mass)
    at_center <- p[keep] == center
    out[keep[at_center]] <- ctx$p$location
    keep <- keep[!at_center]
  }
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
    # Rounding can move a quantile next to a truncation bound just past it. Its
    # tail probabilities are then those of the bound, whatever the units.
    for (bound in c(law$lower, law$upper)) {
      past <- which(is.finite(out) & if (bound == law$lower) out < bound else out > bound)
      for (lower in c(TRUE, FALSE)) if (length(past)) {
        change <- .law_tail(ctx$spec, ctx$p, out[past], lower) - .law_tail(ctx$spec, ctx$p, bound, lower)
        past <- past[which(abs(change) <= 1e-10)]
      }
      out[past] <- bound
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
  if (inherits(law,"bt_mixture")) {
    choice <- sample.int(length(law$laws),n,replace=TRUE,prob=law$probability)
    out <- numeric(n)
    for (j in unique(choice)) out[choice==j] <- bt_rng(law$laws[[j]],sum(choice==j))
    return(out)
  }
  bt_quantile(law, stats::runif(n))
}

# Coordinates exposed to samples, likelihoods, tests and bridges are always
# correlations. Only the JAGS prior primitive lives on the transformed scale.
.correlation_forward <- function(map, z) {
  if (map$link == "logit") {
    m <- map$minimum
    out <- rep(NA_real_, length(z))
    mid <- !is.na(z) & abs(z) < 0.5
    if (any(mid)) {
      out[mid] <- if (m == -1) tanh(z[mid] / 2) else 0.5 * (1 + m) + 0.5 * (1 - m) * tanh(z[mid] / 2)
    }
    hi <- !is.na(z) & z >= 0.5
    if (any(hi)) out[hi] <- 1 - (1 - m) * stats::plogis(-z[hi])
    lo <- !is.na(z) & z <= -0.5
    if (any(lo)) out[lo] <- m + (1 - m) * stats::plogis(z[lo])
    return(out)
  }
  rho <- tanh(z)
  # tanh(atanh(r)) is not necessarily r on every libm. Preserve an
  # explicitly declared endpoint without extending the admissible interval.
  rho[z == atanh(map$minimum)] <- map$minimum
  rho
}
.correlation_inverse <- function(map, rho) {
  if (map$link == "fisher_z") return(atanh(rho))
  m <- map$minimum
  if (m == -1) return(2 * atanh(rho))
  mid <- 0.5 * (1 + m)
  half <- 0.5 * (1 - m)
  out <- rep(NA_real_, length(rho))
  near <- !is.na(rho) & abs(rho - mid) < 0.5 * half
  if (any(near)) out[near] <- 2 * atanh((rho[near] - mid) / half)
  far <- !is.na(rho) & !near
  if (any(far)) out[far] <- log(rho[far] - m) - log1p(-rho[far])
  out
}
.correlation_law <- function(base, link, minimum) {
  .law_context(base)
  .require_proper(base, "the prior of a correlation")
  if (!link %in% c("fisher_z","logit")) .law_error("Unknown correlation scale.")
  map <- list(base = base, link = link, minimum = minimum)
  limits <- .correlation_forward(map, c(base$lower, base$upper))
  if ((link == "fisher_z" && base$lower < atanh(minimum)) || limits[1L] < minimum || limits[2L] > 1) {
    .law_error("The declared correlation prior exceeds admissible values. Use a bounded law or logit scale.")
  }
  if (base$distribution == "point") return(prior("point", list(limits[1L]), prior_weights = base$weight))
  if (limits[1L] >= limits[2L]) .law_error("The correlation prior saturates its scale.")
  structure(list(distribution = link, parameters = map, weight = base$weight, lower = limits[1L],
                 upper = limits[2L], contrast = NULL), class = c("bt_correlation","bt_law"))
}

# A direct site can be perturbed in physical units. A compound or
# transformed law requires its own chart or a likelihood-only graph.
.direct_site <- function(law) {
  !inherits(law,c("structured_law","bt_correlation")) &&
    isTRUE(.law_registry[[law$distribution]]$direct)
}

bt_sampler_scale <- function(law) {
  if (!inherits(law,"bt_law")) .law_error("Expected a declared prior law.")
  if (!.direct_site(law)) return(NULL)
  # The first step of a slice. An improper prior has no width of its own.
  if (.law_improper(law)) return(1)
  width <- diff(bt_quantile(law,c(.25,.75))) / (2*stats::qnorm(.75))
  if (is.finite(width) && width>0) unname(width)
}

# Resolve backend names in the same place as the density declarations.
.law_node <- function(node, distribution) {
  switch(distribution, invgamma = paste0("bt_recip_", node),
         invchi = paste0("bt_precision_", node),
         betaprime = paste0("bt_ratio_", node), node)
}

bt_initial <- function(model, values, branch = NULL) {
  if (!is.null(branch) && !identical(branch,"alternative") && !identical(branch,"null")) {
    .model_stop("Use alternative or null for a gated initial value.")
  }
  if (!inherits(model, "bt_model") || !is.numeric(values) || !is.null(dim(values)) ||
      !length(values) || !.valid_ids(names(values)) || any(!is.finite(values)) ||
      !all(names(values) %in% names(model$priors))) {
    .model_stop("Supply named finite starts for declared scalar priors.")
  }
  result <- list()
  for (id in names(values)) {
    if (id %in% c(names(model$aliases), model$structured$ids)) {
      .model_stop(paste("Use an ungated, independent coordinate to initialize", id))
    }
    node <- model$bindings[[id]]
    law <- model$priors[[id]]
    x <- values[[id]]
    logit_base <- NULL
    if (id %in% names(model$nulls)) {
      if (is.null(branch)) .model_stop("Specify a branch for each gated start.")
      if (branch == "null") law <- model$nulls[[id]]
      side <- if (branch == "alternative") "on" else "off"
      if (!is.null(model$branch_logits[[id]][[side]])) {
        logit_base <- model$branch_logits[[id]][[side]]
      } else {
        matches <- Filter(function(s) identical(s$id,id) && identical(s$active,as.integer(branch=="alternative")),
                          model$sites)
        if (length(matches)!=1L) .model_stop("This gated start requires a direct scalar site.")
        node <- matches[[1L]]$node
      }
      if (inherits(law,"bt_correlation")) {
        if (x<=law$lower || x>=law$upper) .model_stop(paste("Start strictly inside the support of", id))
        x <- .correlation_inverse(law$parameters,x)
        law <- law$parameters$base
      }
    } else if (id %in% names(model$logit_nodes)) {
      logit_base <- model$logit_nodes[[id]]
    }
    if (x <= law$lower || x >= law$upper) .model_stop(paste("Start strictly inside the support of", id))
    if (inherits(law,"bt_correlation")) {
      x <- .correlation_inverse(law$parameters, x)
      node <- .correlation_primitive(node)
      law <- law$parameters$base
    }
    if (!is.null(logit_base)) {
      result[[logit_base]] <- stats::qlogis(x)
      next
    }
    key <- law$distribution
    p <- law$parameters
    value <- switch(key, invgamma = 1/x, invchi = 1/x^2, betaprime = x*p$beta/(p$scale*p$alpha), {
      if (!.direct_site(law)) .model_stop(paste("No independent initial coordinate for", id))
      x
    })
    if (!is.finite(value) || (key %in% c("invgamma","invchi","betaprime") && value == 0)) {
      .model_stop(paste("Cannot represent the initial coordinate of", id))
    }
    result[[.law_node(node,key)]] <- value
  }
  result
}

.sparse_beta <- function(law) {
  identical(law$distribution,"beta") && law$lower==0 && law$upper==1 &&
    min(law$parameters$alpha,law$parameters$beta) < .5
}

# The density of a Beta variable with a small shape is unbounded, that of its
# logit is log-concave. The distribution is in the BayesTools JAGS module.
.beta_logit_code <- function(node, law) {
  .law_context(law)
  .law_statement(node,"dbtbetalogit",c(law$parameters$alpha,law$parameters$beta))
}
