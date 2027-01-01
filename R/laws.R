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

# See `bt_law_jags()` for the model and derivation.
.law_precision <- function(sd) {
  precision <- (1 / sd)^2
  if (!is.finite(precision) || precision == 0) {
    .law_error("The JAGS precision cannot be represented. Rescale the prior.")
  }
  precision
}

# See `bt_law_jags()` for the model and derivation.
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
# See `.moment_density()` for the model and derivation.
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

# See `.moment_density()` for the model and derivation.
.moment_shape <- function(order, df) if (is.null(df)) order + .5 else df / (2*order)
# See `.moment_density()` for the model and derivation.
.moment_log_gamma <- function(distance, tau, order, df) {
  if (is.null(df)) 2*log(distance) - log(tau) - log(2) else order * (log(tau) - 2*log(distance))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Moment and inverse-moment laws
#'
#' Supplies both nonlocal families to `prior()` and their signed Gamma
#' representation to `bt_law_jags()`.
#'
#' @section Model and estimand of a signed radius:
#' For location \eqn{\mu}, positive integer order \eqn{r}, scale parameter
#' \eqn{\tau>0} and independent fair sign \eqn{S}, let \eqn{X=\mu+SD}.
#' With \eqn{G\sim\mathrm{Gamma}(a,1)} the two specifications in the scalar law help are
#' \deqn{D=C G^h,\quad (a,C,h)=(r+1/2,\sqrt{2\tau},1/2)\quad\text{or}\quad(\nu/(2r),\sqrt{\tau},-1/(2r)).}
#' The second uses `df` \eqn{\nu>0}. We need the density, both tails,
#' quantile and sampling law conditional on the requested interval.
#'
#' @section Derivation:
#' 1. At `distance` \eqn{d=|x-\mu|>0}, `log_g` is the logarithm of
#'    \eqn{g=(d/C)^{1/h}}. Since \eqn{|dg/dd|=g/(|h|d)}, one sign gives
#'    \deqn{f(x)=\frac{g^a e^{-g}}{2|h|d\,\Gamma(a)},\qquad f(\mu)=0.}
#'    Thus `multiplier` is \eqn{1/(2|h|)}, either 1 or \eqn{r}. Setting the
#'    log derivative \eqn{(a-g)/h-1} with respect to \eqn{\log d} to zero
#'    gives \eqn{g=a-h}. Solving at mode distance \eqn{m} gives `tau`
#'    \eqn{m^2/(2r)} or \eqn{m^2[(\nu+1)/(2r)]^{1/r}}.
#' 2. The smaller tail is \eqn{P(D\ge d)/2}. Thus `small` is the log of
#'    \eqn{P(G\ge g)/2} for positive \eqn{h}, or \eqn{P(G\le g)/2} for
#'    negative \eqn{h}. This is the lower tail on the left. For its inverse,
#'    `qgamma` takes the log tail probability plus \eqn{\log 2}, then
#'    `radius` restores \eqn{C g^h}. Use `bt_quantile()` for conditional probabilities.
#' 3. Intersect `lo`, `hi` with each side of the center and map its distances
#'    to sorted Gamma bounds \eqn{[l_s,u_s]}. Write \eqn{P_a} for the unit-rate
#'    Gamma CDF and \eqn{A_s=P_a(u_s)-P_a(l_s)}. Retained mass is
#'    \eqn{\sum_s A_s/2}. With both signs present the intervals start at
#'    zero distance, so `mass` needs only one Gamma tail per side.
#'    `.moment_jags()` uses `dgamma(a,1)` truncated to each interval and
#'    `dbern(prob)` with \eqn{\mathrm{prob}=A_+/(A_++A_-)}. Equal intervals
#'    share one draw. One surviving sign is fixed. An unused draw integrates to one.
#' 4. For integer \eqn{k\ge0}, multiply the Gamma density by
#'    \eqn{(s C g^h)^k} on each side. The conditional centered moment is
#'    \deqn{E[(X-\mu)^k\mid L\le X\le U]=\frac{\sum_s(sC)^k\int_{l_s}^{u_s}g^{a+hk-1}e^{-g}\,dg}{\Gamma(a)\sum_s A_s}.}
#'    Without truncation the radial moment is \eqn{C^k\Gamma(a+hk)/\Gamma(a)}
#'    for \eqn{a+hk>0}. Odd signed moments then vanish when finite.
#'
#' @section What must not change:
#' Keep the sign probability and absolute Jacobian. Using fair signs after
#' asymmetric truncation changes both the CDF and the mean.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/scalar-laws.wl`, `tests/testthat/test-maths-laws.R`, `tests/testthat/test-nonlocal-laws.R`
#'
#' @param x Physical values.
#' @param location Center.
#' @param tau Positive scale parameter.
#' @param order Positive integer order.
#' @param df Inverse-moment degrees of freedom or `NULL`.
#' @param log Registry flag for log density.
#' @return Untruncated log densities.
#' @noRd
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

# See `.moment_density()` for the model and derivation.
.moment_cdf <- function(x, location, tau, order, df = NULL, lower.tail, log.p) {
  g <- exp(.moment_log_gamma(abs(x-location), tau, order, df))
  small <- stats::pgamma(g, .moment_shape(order, df), lower.tail = !is.null(df), log.p = TRUE) - log(2)
  ifelse((x <= location) == lower.tail, small, log1p(-exp(small)))
}

# See `.moment_density()` for the model and derivation.
.moment_quantile <- function(p, location, tau, order, df = NULL, lower.tail, log.p) {
  # The scalar quantile evaluator supplies log probabilities on the smaller side.
  if (any(p > -log(2))) .law_error("A nonlocal quantile is unresolved at the center.")
  g <- stats::qgamma(p + log(2), .moment_shape(order, df), lower.tail = !is.null(df), log.p = TRUE)
  radius <- if (is.null(df)) sqrt(tau) * sqrt(2*g) else sqrt(tau) * g^(-1/(2*order))
  if (lower.tail) location - radius else location + radius
}

# See `.moment_density()` for the model and derivation.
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
# See `prior()` for the model and derivation.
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
# See `prior_jeffreys()` for the model and derivation.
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

# See `prior()` for the model and derivation.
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
# See `.law_context()` for the model and derivation.
.law_logdiff <- function(large, small) {
  out <- large + log(-expm1(small - large))
  out[large == small] <- -Inf
  out
}

# See `bt_log_density()` for the model and derivation.
.law_logadd <- function(a, b) {
  largest <- pmax(a,b)
  both <- is.finite(largest)
  if (any(both)) largest[both] <- largest[both] + log1p(exp(-abs(a-b)[both]))
  largest
}

# See `.law_context()` for the model and derivation.
.law_tail <- function(spec, p, x, lower) {
  if (is.null(spec$p)) .improper_error("A prior of prior_jeffreys() is improper. It has no probabilities, quantiles or random draws.")
  do.call(spec$p, c(list(x), unname(p), list(lower.tail = lower, log.p = TRUE)))
}

# Records contain no functions or derived probability caches. Validate the
# record at the boundary, including manual edits to a previously valid law.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Retained probability of a truncated law
#'
#' Provides the common normalizer for density, tails and inversion.
#'
#' @section Model and estimand of the truncation constant:
#' For a continuous base law in `prior()` write \eqn{S=1-F}.
#' The conditional probability of an event is its mass inside
#' \eqn{[L,U]} divided by \eqn{Z=P(L\le X_0\le U)}.
#'
#' @section Derivation:
#' 1. `left` and `right` store \eqn{\log F(L)} and \eqn{\log S(U)}.
#'    At natural bounds the excluded probabilities are zero.
#' 2. If \eqn{F(L)>1/2}, `start` is \eqn{\log S(L)} and `log_mass` is
#'    \eqn{\log[S(L)-S(U)]}. Otherwise take \eqn{\log[F(U)-F(L)]}.
#'    Factoring out the larger probability gives `.law_logdiff()`
#'    \deqn{\log(e^a-e^b)=a+\log[-\mathrm{expm1}(b-a)],\qquad a\ge b.}
#' 3. A retained point has unit mass. Improper kernels keep their arbitrary
#'    constant. A mapped correlation inherits the normalized base context.
#'
#' @section What must not change:
#' Reject an empty support or continuous retained mass below \eqn{10^{-8}}.
#' The support is in the units of the reported parameter.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param law Scalar declaration.
#' @return Bounds, parameters and log probabilities or a mapped context.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scalar priors and their parameters
#'
#' Defines the base laws for `bt_log_density()`, `bt_cdf()`, `bt_quantile()` and
#' `bt_law_jags()`. The parameter order is that of `prior()` in the scalar law help.
#'
#' @section Model and estimand of a prior before observing data:
#' Let \eqn{X_0} have density \eqn{f} and CDF \eqn{F}. For effective limits
#' \eqn{L,U} the declared law is \eqn{X_0\mid L\le X_0\le U}. Its moments, when
#' finite, follow from the incomplete raw moments
#' \deqn{M_k=\int_L^U x^k f(x)\,dx,\qquad E[X^k]=M_k/M_0,\qquad \mathrm{Var}(X)=M_2/M_0-(M_1/M_0)^2.}
#' For a point at \eqn{m} use unit mass there, with moment \eqn{m^k}.
#' The weight belongs to model comparisons and component choice in `bt_mixture()`.
#' It does not enter \eqn{M_0}. Improper densities are defined by `prior_jeffreys()`.
#'
#' @section Derivation:
#' 1. Intersect `truncation` with `support` to get `lower` and `upper`.
#'    The registry supplies the following untruncated laws. Write
#'    \eqn{z=(x-m)/s}, with location \eqn{m} and scale \eqn{s>0}.
#'    For a standardized density \eqn{h}, substitution gives
#'    \deqn{f(x)=h(z)/s,\quad F(x)=H(z),\quad Q(p)=m+sH^{-1}(p).}
#'    For integer \eqn{k\ge0}, expand \eqn{(m+sz)^k} and integrate each power
#'    between the standardized limits. The next formulas give full moments.
#' 2. Normal (`mean`, `sd`) uses \eqn{h(z)=\exp(-z^2/2)/\sqrt{2\pi}} and
#'    \eqn{H=\Phi}. Student (`location`, `scale`, `df` \eqn{\nu}) uses
#'    \deqn{h(z)=\frac{\Gamma((\nu+1)/2)}{\sqrt{\nu\pi}\Gamma(\nu/2)}(1+z^2/\nu)^{-(\nu+1)/2}.}
#'    `pt` and `qt` integrate and invert this density. The Cauchy has
#'    \eqn{\nu=1}, so \eqn{H(z)=1/2+\arctan(z)/\pi}.
#'    Laplace uses \eqn{h(z)=e^{-|z|}/2}. Integration on the negative side gives
#'    \eqn{H(z)=e^z/2}, hence \eqn{H^{-1}(p)=\log(2p)} for \eqn{p\le1/2}.
#'    Reflect for the other half. Symmetry gives mean \eqn{m} when it exists.
#'    Substituting \eqn{z^2/2}, \eqn{z^2/\nu} and \eqn{|z|} respectively yields
#'    \deqn{E|Z|^k=\frac{2^{k/2}\Gamma((k+1)/2)}{\sqrt\pi},\quad
#'    \frac{\nu^{k/2}B((k+1)/2,(\nu-k)/2)}{B(1/2,\nu/2)}\ (k<\nu),\quad \Gamma(k+1).}
#'    Thus the variances are \eqn{s^2}, \eqn{s^2\nu/(\nu-2)} for \eqn{\nu>2},
#'    and \eqn{2s^2}. For nonlocal laws see `.moment_density()`.
#' 3. For Gamma shape \eqn{a} and rate \eqn{b} (`rate` or reciprocal `scale`),
#'    write \eqn{P_a} for the unit-rate Gamma CDF.
#'    \deqn{f(x)=b^a x^{a-1}e^{-bx}/\Gamma(a),\quad F(x)=P_a(bx),\quad Q(p)=P_a^{-1}(p)/b,\quad x>0.}
#'    Multiplication by \eqn{x^k} raises the shape. Hence
#'    \deqn{M_k=b^{-k}\frac{\Gamma(a+k)}{\Gamma(a)}[P_{a+k}(bU)-P_{a+k}(bL)]\quad(a+k>0).}
#'    Exponential sets \eqn{a=1}, giving \eqn{F(x)=1-e^{-bx}}.
#' 4. For inverse gamma set \eqn{c=1}, \eqn{a} to `shape` and \eqn{b} to `scale`.
#'    For inverse chi set \eqn{c=2}, \eqn{a=\nu/2}, \eqn{b=\nu s^2/2}.
#'    Then \eqn{G=X_0^{-c}} has the preceding Gamma law. The map decreases with
#'    derivative \eqn{-cx^{-c-1}}, so for \eqn{x>0}
#'    \deqn{f(x)=\frac{c b^a}{\Gamma(a)}x^{-ca-1}e^{-b/x^c},\quad F(x)=1-P_a(b/x^c),\quad Q(p)=[b/P_a^{-1}(1-p)]^{1/c}.}
#'    Use the Gamma moment of order \eqn{-k/c} from \eqn{U^{-c}} to \eqn{L^{-c}}.
#' 5. For Beta shapes `alpha`, `beta` denoted by \eqn{a,b}, write \eqn{I_x(a,b)}
#'    for the regularized incomplete beta function. On \eqn{0<x<1},
#'    \deqn{f(x)=x^{a-1}(1-x)^{b-1}/B(a,b),\quad F(x)=I_x(a,b),\quad Q(p)=I^{-1}_p(a,b).}
#'    Beta prime multiplies the odds by `scale` \eqn{s}. For \eqn{x>0}, the inverse
#'    \eqn{u=x/(s+x)} has derivative \eqn{s/(s+x)^2}. Thus
#'    \deqn{f(x)=\frac{(x/s)^{a-1}}{s B(a,b)(1+x/s)^{a+b}},\quad F(x)=I_u(a,b),\quad Q(p)=sQ_B(p)/(1-Q_B(p)),}
#'    with Beta quantile \eqn{Q_B}. `far` uses \eqn{1-u\sim\mathrm{Beta}(b,a)}.
#'    Multiplication by \eqn{x^k} shifts the Beta shapes to \eqn{a+k,b} or,
#'    for scaled odds, \eqn{a+k,b-k}. Integrate between the corresponding
#'    Beta limits and multiply the probability by the new beta constant
#'    divided by the old one and, for odds, by \eqn{s^k}. These shifted-law
#'    formulas require positive shapes. Otherwise use the defining integral.
#' 6. Uniform on \eqn{[l,u]} has constant density \eqn{1/(u-l)}, linear
#'    CDF \eqn{(x-l)/(u-l)} inside and quantile \eqn{l+p(u-l)}.
#'    After truncation its moment is \eqn{(U^{k+1}-L^{k+1})/[(k+1)(U-L)]}.
#'    Lognormal takes \eqn{z=(\log x-m)/s} with `meanlog`, `sdlog`.
#'    \deqn{f(x)=\Phi'(z)/(sx),\quad F(x)=\Phi(z),\quad Q(p)=\exp(m+s\Phi^{-1}(p)).}
#'    Completing the square in \eqn{k\log x-z^2/2} gives \eqn{M_k} as
#'    \eqn{e^{km+k^2s^2/2}} times the normal probability between the log
#'    bounds with mean \eqn{m+ks^2} and SD \eqn{s}.
#' 7. A Dirichlet declaration instead records `alpha` for a simplex.
#'    With \eqn{A=\sum_i a_i}, its density in the first \eqn{d-1} shares is
#'    \deqn{\Gamma(A)\prod_{i=1}^d [u_i^{a_i-1}/\Gamma(a_i)],\qquad u_d=1-\sum_{i<d}u_i.}
#'    Each share for \eqn{d>1} has Beta shapes \eqn{a_i,A-a_i}. The compiler
#'    binds the joint allocation, for example with `ddirch` for ordered
#'    increments. There is no scalar CDF for the declaration.
#'
#' @section What must not change:
#' Use the stated scale or rate in each family. Apply the truncation once,
#' including when a latent variable reverses the order of the bounds.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-maths-laws.R`, `maths/checks/scalar-laws.wl`
#'
#' @param distribution Family name.
#' @param parameters Family parameters in named or positional order.
#' @param truncation Optional bounds in physical units.
#' @param prior_weights Positive relative weight.
#' @return A law declaration with its effective support.
#' @name prior
#' @noRd
NULL

#' Create a prior distribution
#'
#' Declare a scalar prior by its distribution, parameters and truncation
#' limits, or a Dirichlet prior for an allocation. Use [plot.bt_law()] to
#' display a scalar prior.
#'
#' @param distribution A distribution name. Matching ignores case, spaces,
#'   periods, underscores and hyphens.
#' @param parameters A list of finite numeric scalars, either fully named or
#'   in the order below. For a Dirichlet prior supply a vector `alpha` of
#'   finite positive concentrations with finite sum and optional distinct names.
#' @param truncation List of `lower` and `upper` limits. A single named bound
#'   suffices for one-sided truncation. Limits intersect the natural support.
#'   The default leaves the distribution untruncated.
#' @param prior_weights Positive finite relative weight. For example,
#'   [prior_mixture()] normalizes component weights to probabilities.
#'   The weight does not scale the density. When comparing an alternative
#'   and its null, their relative weights set the prior odds of inclusion
#'   before joint restrictions on the gates.
#'
#' @details
#' The scalar distributions take the following parameters in order.
#' \describe{
#' \item{\code{normal}}{\code{mean}, \code{sd}. Also \code{"norm"}.}
#' \item{\code{t}}{\code{location}, \code{scale}, \code{df}. Also \code{"student"} or \code{"student-t"}.}
#' \item{\code{laplace}}{\code{location}, \code{scale}. The standard deviation
#' is the scale times \eqn{\sqrt{2}}. Also \code{"doubleexponential"}.}
#' \item{\code{cauchy}}{\code{location}, \code{scale}.}
#' \item{\code{moment}}{Nonzero mode distance, with optional named \code{order}
#' and \code{location}. Also \code{"pmom"}.}
#' \item{\code{invmoment}}{Nonzero mode distance and \code{df}, with optional
#' named \code{order} and \code{location}. Also \code{"pimom"} and
#' \code{"inverse-moment"}. A named \code{nu} can replace \code{df}.}
#' \item{\code{point}}{\code{location}. Also \code{"spike"}.}
#' \item{\code{gamma}}{\code{shape}, \code{rate}. A named \code{scale} can replace \code{rate}.}
#' \item{\code{invchi}}{\code{scale}, \code{df}. The reciprocal square has
#' a gamma distribution with shape \code{df/2} and rate \code{df * scale^2 / 2}.}
#' \item{\code{invgamma}}{\code{shape}, \code{scale}. The reciprocal is gamma
#' with the same shape and rate equal to this scale. Also \code{"inverse-gamma"}.}
#' \item{\code{beta}}{\code{alpha}, \code{beta}.}
#' \item{\code{betaprime}}{\code{alpha}, \code{beta}, \code{scale}. The scale
#' times the odds of a beta variable.}
#' \item{\code{uniform}}{\code{lower}, \code{upper}. Also accepts \code{a}, \code{b}.
#' The bounds must increase and have finite width. Also \code{"unif"}.}
#' \item{\code{exponential}}{\code{rate} or a named \code{scale}. Also \code{"exp"}.}
#' \item{\code{lognormal}}{\code{meanlog}, \code{sdlog}. Also \code{"lnorm"}.}
#' }
#' Scales, shapes, rates and degrees of freedom must be positive. Continuous
#' truncation must retain at least \code{1e-8} of the original probability.
#' An empty continuous interval or a truncation that excludes the declared
#' point raises `BayesTools_invalid_law`, a subclass of `BayesTools_law_error`.
#' An unresolved or insufficient retained mass raises
#' `BayesTools_prior_truncation_mass`. A named gamma or exponential `scale`
#' is converted to its reciprocal rate.
#'
#' The Johnson-Rossell moment and inverse-moment priors have zero density at their `location`
#' (default 0) and symmetric modes. Supply the distance from the center to
#' either mode as `mode` or use its absolute value as the first positional
#' argument. A negative mode denotes the same symmetric law. Alternatively
#' specify `tau` by name. For positive integer order \eqn{r} (default 1),
#' mode distance \eqn{m} and degrees of freedom \eqn{\nu}, the moment law uses
#' \eqn{\tau = m^2/(2r)} and the inverse-moment law uses
#' \eqn{\tau = m^2 ((\nu+1)/(2r))^{1/r}}.
#'
#' With independent fair sign \eqn{S} and a unit-rate Gamma variate \eqn{G},
#' the centered moment variate is \eqn{S\sqrt{2\tau G}} with shape
#' \eqn{r + 1/2}. The inverse-moment variate is
#' \eqn{S\sqrt{\tau} G^{-1/(2r)}} with shape \eqn{\nu/(2r)}.
#' A truncation crossing the center assigns each sign its retained prior
#' probability, normalized across the two signs. Reserve the auxiliary
#' JAGS prefixes `bt_sign_`, `bt_radius_` and `bt_negative_`.
#'
#' `prior("dirichlet", list(alpha = ...))` declares positive
#' concentrations for a simplex allocation. It can be passed to
#' [prior_ordered()] or to a random variance allocation. Use
#' a concentration per increment for an ordered term. The declaration
#' itself has no one-dimensional density or quantile.
#' It cannot be truncated or plotted directly. See [prior_jeffreys()] for the improper laws
#' `"flat"`, `"reciprocal"` and `"gammashape"` with empty parameter lists.
#'
#' @returns A `bt_law` containing `distribution`, `parameters`, `weight`,
#' `lower`, `upper` and `contrast`. A Dirichlet declaration also has class
#' `bt_dirichlet`.
#' @seealso [bt_log_density()], [prior_factor()], [prior_jeffreys()],
#'   [stats::Normal], [stats::Lognormal], [stats::Cauchy], [stats::Beta],
#'   [stats::Exponential]
#' @examples
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#' p2 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1),
#'             truncation = list(lower = 0, upper = Inf))
#' plot(p1)
#'
#' # Nonlocal priors centered on zero
#' p3 <- prior("moment", list(mode = 0.5))
#' p4 <- prior("invmoment", list(mode = 0.5, df = 3))
#' p5 <- prior("pmom", list(tau = 0.125))
#' p6 <- prior("pimom", list(tau = 0.5, nu = 3))
#' prior("moment", list(-0.5))
#' prior("invmoment", list(tau = 0.5, df = 3), list(lower = 0))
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional Jeffreys priors
#'
#' Declares kernels evaluated by `bt_log_density()` and the JAGS module.
#'
#' @section Model and estimand of one parameter with the others held fixed:
#' For likelihood \eqn{p(y\mid t)} use
#' \deqn{\pi(t)\propto\sqrt{I(t)},\qquad I(t)=-E_t[\partial_t^2\log p(Y\mid t)].}
#' The three choices in the scalar law help are a location, a positive scale
#' and a Gamma shape at a fixed mean.
#'
#' @section Derivation:
#' 1. In a regular location family translating the observation removes the
#'    parameter from the expected curvature. For a scale family
#'    \eqn{p(y\mid t)=h(y/t)/t}, each derivative brings a factor \eqn{1/t}
#'    after standardization. The kernels are 1 and \eqn{1/t}.
#' 2. For Gamma shape \eqn{a} and known mean \eqn{m}, rate is \eqn{a/m}.
#'    \deqn{\ell=a\log(a/m)-\log\Gamma(a)+(a-1)\log y-ay/m,\qquad -\ell''=\psi_1(a)-1/a.}
#'    `.log_gamma_shape_information()` returns the log difference at `x`
#'    equal to \eqn{a}. The log kernel is half of this.
#' 3. At small shape the trigamma recurrence gives leading term \eqn{a^{-2}}.
#'    Below \eqn{10^{-8}} use this term. Above 50 subtract the leading
#'    \eqn{1/a} analytically in the trigamma expansion, leaving
#'    \deqn{I(a)\simeq[1+1/(3a)-1/(15a^3)+1/(21a^5)]/(2a^2).}
#'
#' @section What must not change:
#' The mean stays fixed when differentiating. These are improper kernels
#' with no CDF, quantiles, simulation or normalized moments. The arbitrary
#' factor must cancel for evidence comparisons. At zero R returns the
#' divergent right limit for scale and Gamma shape, while the JAGS
#' module excludes zero from both supports.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-jeffreys.R`, `maths/checks/scalar-laws.wl`
#'
#' @param type Location, scale or Gamma shape.
#' @return An improper scalar law.
#' @name prior_jeffreys
#' @noRd
NULL

#' Improper Jeffreys priors
#'
#' Declare an unnormalized prior for a location, a scale, or the shape of
#' a gamma distribution given its mean.
#'
#' @param type Required. Use `"location"` for density 1 on the real line,
#'   `"scale"` for \eqn{1/\sigma} on positive scales or `"gamma_shape"` for
#'   \eqn{\sqrt{\psi_1(a)-1/a}} on positive shapes, where \eqn{\psi_1} is
#'   the trigamma function.
#'
#' @details
#' Check that the posterior is proper for the likelihood and data at hand.
#' For example, the Gaussian model with a flat intercept and reciprocal
#' scale prior has an improper posterior for a constant response.
#' [bt_regression()] checks that the design separates the coefficients
#' with flat priors. If the columns with improper priors are linearly
#' dependent it signals `BayesTools_improper_posterior`. Passing this
#' check does not establish posterior propriety. For a factor use `prior_factor("flat", list())`.
#' For an ordinary scalar parameter, [bt_fit()] supplies a default initial
#' value of zero for a location and one for a scale or shape. These
#' are starting values only. A draw from the improper law cannot supply
#' a starting value.
#'
#' [bt_log_density()] evaluates the log kernel. At zero its R result for
#' scale and gamma shape is `Inf`. Use strictly positive values for these
#' parameters in JAGS. Improper priors have no probabilities, quantiles
#' or random draws. Truncation, use in a mixture, use on an excludable
#' term and use as a random-effect SD prior raise `BayesTools_prior_improper`.
#'
#' The arbitrary normalizing constant cancels only for models with the
#' same improper priors on the same parameters. [bt_bridge()] records
#' `improper_priors`. When comparing bridge records, [bf()] and [post_prob()]
#' reject a mismatch with `BayesTools_improper_prior_mismatch`.
#'
#' @returns A `bt_law` with an empty parameter list and unit weight.
#' @seealso [prior()], [bt_initial()]
#' @examples
#' mu <- prior_jeffreys("location")
#' sigma <- prior_jeffreys("scale")
#' mu
#' bt_log_density(sigma, c(0.5, 1, 2))
prior_jeffreys <- function(type = c("location", "scale", "gamma_shape")) {
  if (missing(type)) .law_error("Name the kind of the parameter, \"location\", \"scale\" or \"gamma_shape\".")
  if (!is.character(type) || length(type) != 1L || !type %in% c("location", "scale", "gamma_shape")) {
    .law_error("Use the Jeffreys prior of a \"location\", a \"scale\" or a \"gamma_shape\".")
  }
  prior(switch(type, location = "flat", scale = "reciprocal", gamma_shape = "gammashape"), list())
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint law of a factor term
#'
#' Declares coefficient coordinates for the regression design and structured draws.
#'
#' @section Model and estimand of a contrast of factor coefficients:
#' In a fixed contrast basis let \eqn{b} be the coefficient vector and
#' \eqn{w^\top b} a level contrast. Centered codings allow untruncated
#' zero-centered Gaussian or joint Student laws (including Cauchy),
#' a zero point or the improper flat kernel. Other codings use independent
#' scalar coordinates. The joint Student prior gives
#' \eqn{w^\top b\sim t_\nu(0,s\|w\|_2)} for nonzero \eqn{w}.
#'
#' @section Derivation:
#' 1. For the centered Gaussian, \eqn{b=sZ} with \eqn{Z\sim N(0,I)},
#'    so \eqn{w^\top Z\sim N(0,w^\top w)}. A zero point fixes the vector.
#' 2. For `joint`, draw one independent \eqn{V\sim\chi^2_\nu}.
#'    Then \eqn{S=s\sqrt{\nu/V}} has `invchi` law since
#'    \eqn{S^{-2}=V/(\nu s^2)}. The ridge declaration sets \eqn{b=SZ}.
#'    Dividing the projected normal by \eqn{\sqrt{V/\nu}} proves the
#'    Student result. `factor_law` records the single-coordinate marginal.
#' 3. `mcauchy` sets `df` to one. The joint Student density depends only on
#'    the length of \eqn{b}, so rotations within a centered basis preserve it.
#'
#' @section What must not change:
#' Share the scale across the whole term, including interactions. Separate
#' Student draws have the same marginals but change general contrasts.
#'
#' @section Decisions:
#' `2027-01-01-contrasts-decide-the-prior-family`
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`, `tests/testthat/test-joint-design.R`
#'
#' @param distribution Scalar or multivariate family.
#' @param parameters Family parameters.
#' @param truncation Scalar bounds where allowed.
#' @param prior_weights Relative weight.
#' @param contrast Coding of the term.
#' @return A contrast declaration or a joint ridge prior.
#' @name prior_factor
#' @noRd
NULL

#' Create a prior for a factor predictor
#'
#' Record how a factor is coded and which prior applies to the coefficients
#' of its design columns.
#'
#' @param distribution The distribution. Mean-difference and orthonormal contrasts need a
#'   multivariate one: `"mnormal"`, `"mt"`, `"mcauchy"` or `"point"` (also
#'   `"mpoint"`). Treatment and independent contrasts need a univariate one of
#'   [prior()]. `"flat"` is available for all contrasts.
#' @param parameters Parameters of the corresponding normal, point, Student
#'   or Cauchy distribution for the multivariate names. Otherwise use the
#'   parameters for [prior()].
#' @inheritParams prior
#' @param contrast Factor coding. `"meandif"` measures differences from the
#'   grand mean with unit row norms. `"orthonormal"` uses orthonormal columns
#'   centered on the grand mean. `"treatment"` (also `"dummy"`) compares
#'   levels with the first level. `"independent"` uses one column per level.
#'
#' @details
#' The design fixes the coding. Under declared coding removing the
#' intercept leaves the contrasts unchanged. Use `"independent"` for
#' one coefficient per level. A plain `prior("point", list(0))` fixes
#' every coefficient of a term to zero without declaring its contrast.
#' See [bt_expand_priors()] for the priors that the contrasts of a term allow.
#'
#' The centered contrasts (`"meandif"` and `"orthonormal"`) accept an
#' untruncated normal with mean zero, a point at zero, a flat prior
#' or a centered multivariate Student prior. For a factor with `k` levels,
#' the SD of a deviation from the unweighted grand mean under the normal prior is
#' the supplied SD for `"meandif"` and that SD times \eqn{\sqrt{1-1/k}}
#' for `"orthonormal"`. With independent coding and a free intercept,
#' separation of the intercept from all level coefficients depends on
#' the priors.
#'
#' For centered contrasts, `"mt"` uses location zero, positive scale and
#' degrees of freedom. `"mcauchy"` uses one degree of freedom.
#' The entire vector shares an inverse-chi scale with those parameters,
#' as in [prior_regularized()]. Thus a linear contrast with
#' weights \eqn{w} is Student distributed, with scale multiplied by
#' \eqn{\sqrt{\sum_j w_j^2}}. A shared Student vector cannot be truncated.
#' Use [bt_structured_rng()] for simulation on a design.
#'
#' @returns A `bt_law` with its contrast. For `"mt"` and `"mcauchy"` the
#' result is a `structured_law` with a shared scale and a marginal `factor_law`.
#' @seealso [prior()], [bt_design()], [prior_ordered()]
#' @examples
#' p1 <- prior_factor(distribution = "mnormal", contrast = "orthonormal",
#'                    parameters = list(mean = 0, sd = 1))
#' prior_factor("normal", list(0, 0.25), contrast = "treatment")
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
  centered <- contrast %in% c("orthonormal", "meandif")
  normal <- key %in% c("mnorm", "mnormal", "multivariatenormal", "multivariatenorm")
  point <- key %in% c("mspike", "mpoint")
  if (!centered && (normal || point)) {
    .law_error(paste0("The ", contrast, " contrasts require a univariate prior distribution."))
  }
  law <- prior(if (normal) "normal" else if (point) "point" else key, parameters, truncation, prior_weights)
  if (inherits(law, "bt_dirichlet")) .law_error("A Dirichlet law is not a prior of the coefficients of a factor.")
  if (centered && !normal && !law$distribution %in% c("point", "flat")) {
    .law_error(paste0("The ", contrast, " contrasts require a multivariate prior distribution: \"mnormal\", \"mt\" or \"mcauchy\"."))
  }
  if (centered) {
    if (law$distribution != "flat" && (!law$distribution %in% c("normal", "point") || law$parameters[[1L]] != 0) ||
        (law$distribution == "normal" && (law$lower != -Inf || law$upper != Inf))) {
      .law_error("Centered factors require an untruncated zero-centered joint law or a zero point.")
    }
  }
  law$contrast <- contrast
  law
}

.correlation_primitive <- function(node) paste0(node, "Primitive")

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' JAGS representation of scalar laws
#'
#' Builds a direct or latent prior statement for the model compiler.
#'
#' @section Model and estimand of the law of a reported node:
#' The marginal distribution of `node` must equal `prior()` on its
#' effective interval. A latent construction must integrate to the
#' same density as `bt_log_density()` in physical coordinates.
#'
#' @section Derivation:
#' 1. `lo` and `hi` omit natural bounds. `.law_statement()` adds
#'    `T(lo,hi)` for the remaining limits. Normal and lognormal use
#'    `dnorm` and `dlnorm` with mean and inverse squared SD on the
#'    corresponding scale. Matching \eqn{z^2=(x-m)^2/s^2} in `dt`
#'    gives precision \eqn{s^{-2}} for Student and Cauchy (`df` one).
#'    `ddexp` takes rate \eqn{1/s} since the exponent is \eqn{-|x-m|/s}.
#' 2. `dgamma` takes shape and rate, `dexp` rate and `dbeta` the two
#'    shapes. `dunif` takes the intersected limits directly. A point is
#'    an assignment. The flat, reciprocal and Gamma-shape kernels of
#'    `prior_jeffreys()` use `dbtflat`, `dbtreciprocal`, `dbtgammashape`
#'    with arbitrary factor one.
#' 3. For inverse gamma and inverse chi sample the Gamma variable
#'    \eqn{G=X^{-c}} from `prior()` with \eqn{c=1,2} respectively.
#'    The bounds become \eqn{[U^{-c},L^{-c}]} and `node` is
#'    \eqn{G^{-1/c}}. For beta prime let independent unit-rate Gammas
#'    \eqn{A,B} have shapes \eqn{a,b}. Their ratio is the odds of
#'    \eqn{A/(A+B)}. Hence
#'    \deqn{R=(A/a)/(B/b)\sim F_{2a,2b},\qquad X=(sa/b)R.}
#'    `df` generates `ratio` with bounds divided by `unit` \eqn{=sa/b}.
#' 4. `.moment_density()` gives the truncated Gamma and sign construction.
#'    A correlation transforms its primitive as in `.correlation_law()`.
#'    The compiler can also choose `.beta_logit_code()` for a Beta variable.
#'
#' @section What must not change:
#' Transform bounds along with the variable. The deterministic map already
#' induces the physical Jacobian. Adding it to the latent prior changes the law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-jeffreys.R`
#'
#' @param law Scalar declaration.
#' @param node JAGS identifier.
#' @return JAGS statements for the reported node.
#' @name bt_law_jags
#' @noRd
NULL

#' Evaluate a scalar prior and write JAGS code
#'
#' Use the same distribution, parameters and effective support for JAGS code,
#' log densities, random draws, cumulative probabilities and quantiles.
#'
#' @param law A scalar law from [prior()], [prior_factor()] or [prior_jeffreys()].
#'   For joint Student factors use [bt_structured_rng()] on the design.
#' @param node A JAGS identifier, optionally with positive integer or identifier
#'   indices, for example `"beta[2]"`.
#' @param x Numeric evaluation values without missing entries.
#' @param n Nonnegative integer number of draws.
#' @param p Numeric probabilities between zero and one, inclusive.
#' @param side `-1` or `1` for the negative or positive values only.
#'
#' @details
#' The log density uses the retained mass as its normalizer. At a point prior
#' it returns the log probability mass, zero at the declared point and
#' `-Inf` elsewhere. The CDF includes its right endpoint, and the zero and
#' one quantiles return the support endpoints.
#' At extreme finite inputs, inverse gamma, moment and inverse-moment
#' log densities can return `-Inf` without a warning when a calculation
#' overflows. This value alone cannot identify the support.
#'
#' [bt_mixture()] laws support simulation, probabilities and quantiles.
#' For a mixture with a point component select a component before requesting
#' a log density. `bt_law_jags()` takes a single law.
#' An improper law has a log kernel and a JAGS statement but no CDF,
#' quantiles or random draws. See [prior_jeffreys()] for its support.
#'
#' The JAGS statement uses precision for normal, t, Cauchy and lognormal
#' laws. An inverse gamma uses a gamma auxiliary node prefixed with
#' `bt_recip_`. Reserve that name in the surrounding model. Point laws
#' produce deterministic assignments.
#' Inverse chi and beta prime priors use the prefixes `bt_precision_`
#' and `bt_ratio_`. See [prior()] for the auxiliary nodes of moment laws.
#'
#' @returns `bt_law_jags()` returns a character string, including the node name.
#' The density, simulation, CDF and quantile functions return numeric vectors with one result per input
#' value or, for `bt_rng()`, one per requested draw. `bt_tail_index()`
#' returns the order below which the absolute moments of the law are finite, `Inf` if
#' all are. The mean needs an index above one and the variance an index above two.
#' The index is zero for an improper prior and the minimum component index
#' for a mixture. `bt_light_tails()` returns whether the law is normal or bounded.
#' `bt_zero_order()` returns the power with which the probability within a small
#' distance from zero vanishes, up to logarithms, and `Inf` if it vanishes faster. A
#' point at zero returns one, and a mixture the smallest value of its components.
#' @seealso [prior()], [bt_law_probability()]
#' @examples
#' tau <- prior("normal", list(mean = 0, sd = 0.25), truncation = list(lower = 0))
#' bt_law_jags(tau, "tau")
#' bt_log_density(tau, c(-0.2, 0, 0.2))
#' bt_cdf(tau, bt_quantile(tau, c(0.1, 0.5, 0.9)))
#' bt_rng(tau, 3)
#' @name laws
#' @aliases bt_law_jags
#' @rdname laws
#' @order 1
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Log density or log mass in physical units
#'
#' Scores scalar priors for model calculations and prior curves.
#'
#' @section Model and estimand of a prior ordinate:
#' For a continuous law the target is the log density with respect to
#' Lebesgue measure. For a single point it is the log probability at `x`.
#'
#' @section Derivation:
#' 1. `.law_log_density()` sets values outside the effective interval to
#'    \eqn{-\infty}. Inside it subtracts `log_mass` from the base log density
#'    in `prior()`. A point returns zero only at its location.
#' 2. For a correlation use the inverse Jacobian in `.correlation_law()`.
#'    For an entirely continuous mixture sum the normalized component
#'    densities with weights \eqn{\pi_j} from `bt_mixture()`.
#'    `parts` contains \eqn{\log\pi_j+\log f_j(x)}. `.law_logadd()` uses
#'    \deqn{\log(e^a+e^b)=\max(a,b)+\log(1+e^{-|a-b|})}
#'    for finite terms, retaining the larger infinite limit where applicable.
#'
#' @section What must not change:
#' A mixture containing any point requires component resolution.
#' An isolated mass and a density have different units.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-component-law.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param law Prior law.
#' @param x Evaluation values.
#' @return One log ordinate per value.
#' @name bt_log_density
#' @noRd
NULL

#' @rdname laws
#' @order 2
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

# See `bt_log_density()` for the model and derivation.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional cumulative probability and both tails
#'
#' Provides prior probabilities and the tails used to invert a mixture.
#'
#' @section Model and estimand of the right-continuous CDF:
#' For a proper prior \eqn{X}, return \eqn{P(X\le x)}. For a single
#' component `.law_log_tails()` gives its log and \eqn{\log P(X>x)}.
#' Mixture comparisons combine the component log tails.
#'
#' @section Derivation:
#' 1. For a point at \eqn{m}, use \eqn{1[x\ge m]}. Continuous laws give
#'    zero at or below `lower` and one at or above `upper`.
#' 2. With the base CDF \eqn{F}, survival \eqn{S} and normalizer \eqn{Z}
#'    from `.law_context()`, the interior probabilities are
#'    \deqn{P(X\le x)=[F(x)-F(L)]/Z=[S(L)-S(x)]/Z,}
#'    \deqn{P(X>x)=[F(U)-F(x)]/Z=[S(x)-S(U)]/Z.}
#'    `mass` uses the context's tail. For both log tails `left_half`
#'    chooses the differences in \eqn{F} when \eqn{F(x)\le 1/2}, otherwise
#'    in \eqn{S}. Subtract `log_mass` from `num_lo` and `num_hi`.
#' 3. A symmetric nonlocal prior has exactly half its mass on each side.
#'    For increasing correlation maps use the inverse image. For mixtures
#'    use `.mixture_cdf_eval()`.
#'
#' @section What must not change:
#' Include the atom at the query in the lower tail only. Preserve the
#' smaller probability without subtracting a rounded CDF from one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param law Proper scalar law or mixture.
#' @param x Evaluation values.
#' @return Lower-tail probabilities.
#' @name bt_cdf
#' @noRd
NULL

#' @rdname laws
#' @order 4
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

# See `bt_cdf()` for the model and derivation.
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
# See bt_tail_index() for the model and derivation.
#' @rdname laws
#' @order 7
bt_light_tails <- function(law) {
  if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, bt_light_tails, NA)))
  if (inherits(law, "budget_law")) return(all(is.finite(c(law$lower, law$upper))) || bt_light_tails(law$budget$total))
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized")) return(law$family == "ridge" && is.numeric(law$scale))
    parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
    return(identical(law$distribution, "ordered") && all(vapply(parts, bt_light_tails, NA)))
  }
  law$distribution %in% c("point", "normal") || (is.finite(law$lower) && is.finite(law$upper))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Order of prior mass near zero
#'
#' Classifies the behavior of a coefficient, an SD or a share near zero, before
#' products and for tests at zero.
#'
#' @section Model and estimand of the prior order at zero:
#' For a law without a point at zero, return
#' \deqn{a=\lim_{\epsilon\downarrow0}\frac{\log P(|X|<\epsilon)}{\log\epsilon},}
#' so that a density behaves as \eqn{|x|^{a-1}} up to logarithmic factors. Use
#' infinity for support away from zero or decay faster than any power.
#' A point at zero returns one, a flag. Callers treat its probability separately.
#'
#' @section Derivation:
#' 1. A positive finite density at zero gives order one. The gamma shape and the first
#'    beta or beta-prime shape give \eqn{a} after factoring out \eqn{x^{a-1}}.
#' 2. The density of a moment prior of order \eqn{k} contains \eqn{(x-\mu)^{2k}},
#'    hence order \eqn{2k+1} for location \eqn{\mu=0}. An inverse-moment prior
#'    vanishes faster than any power at its location. With another location both
#'    have a positive density at zero.
#' 3. Lognormal, inverse gamma and inverse chi densities vanish faster than any power.
#'    Other laws use the finite log density at zero.
#' 4. The smallest component order dominates a mixture. An improper kernel returns
#'    zero, for \eqn{dx/x}. A structured law returns infinity because it is not
#'    assessed. `.budget_zero_order()` gives the order in a divided total.
#'
#' @section What must not change:
#' Order one does not give the value of the density, and infinity for a
#' structured law is not a statement about it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`
#'
#' @param law Scalar law or mixture.
#' @return An exponent, infinity, or zero for an improper law.
#' @name bt_zero_order
#' @noRd
NULL

#' @rdname laws
#' @order 8
bt_zero_order <- function(law) {
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, bt_zero_order, 0)))
  if (inherits(law, "budget_law")) return(.budget_zero_order(law))
  if (inherits(law, "structured_law")) return(Inf)
  if (.law_improper(law)) return(0)
  if (law$lower > 0 || law$upper < 0) return(Inf)
  if (law$distribution %in% c("moment", "invmoment")) {
    if (law$parameters$location != 0) return(1)
    return(if (law$distribution == "moment") 2 * law$parameters$order + 1 else Inf)
  }
  if (law$lower < 0) return(1)
  switch(law$distribution,
    gamma = law$parameters$shape,
    beta = , betaprime = law$parameters$alpha,
    exponential = , uniform = , normal = , t = , cauchy = 1,
    lognormal = , invgamma = , invchi = Inf,
    if (is.finite(bt_log_density(law, 0))) 1 else Inf
  )
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Existence of absolute prior moments
#'
#' Identifies the orders that can be used in moment calculations.
#'
#' @section Model and estimand of the moment threshold:
#' For a proper law return \eqn{\sup\{k>0:E|X|^k<\infty\}}. With a
#' negative or positive `side`, use only the values on that side of zero.
#'
#' @section Derivation:
#' 1. A surviving tail with density asymptotic to \eqn{C|x|^{-1-a}}
#'    contributes a multiple of \eqn{\int_1^\infty t^{k-1-a}\,dt}.
#'    This converges exactly for \eqn{k<a}.
#' 2. Read off \eqn{a} from `prior()` and `.moment_density()`. It is
#'    `df` for Student, inverse chi and inverse moment, one for Cauchy,
#'    `shape` for inverse gamma and `beta` for beta prime.
#' 3. Two finite bounds remove both tails. Other proper families have all
#'    positive moments. A positive mixture has finite absolute moment only
#'    if every component does, giving the minimum index.
#' 4. A side with a finite bound has all moments.
#' 5. An unbounded coordinate of `bt_total_budget()` is the total times a bounded
#'    multiple that is independent of it, and has the index of the total. A unit
#'    variance adds the factor \eqn{c(\psi)^{-1/2}}, which can be unbounded. The index
#'    stays if \eqn{E\,c(\psi)^{-k/2}<\infty} for \eqn{k} up to it. The share is
#'    bounded and has all moments.
#' 6. `bt_light_tails()` identifies structured laws with only normal or bounded
#'    parts, which have all moments. The index of another structured law is zero,
#'    a flag for an index that is not known.
#'
#' @section What must not change:
#' At a finite threshold the moment diverges. Zero for an improper kernel
#' is a sentinel. Its moments are undefined.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`
#'
#' @param law Scalar law or mixture.
#' @param side Negative or positive values only, or both.
#' @return A threshold, infinity, or zero for an improper law.
#' @name bt_tail_index
#' @noRd
NULL

#' @rdname laws
#' @order 6
bt_tail_index <- function(law, side = 0) {
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, bt_tail_index, 0, side = side)))
  if ((side < 0 && law$lower > -Inf) || (side > 0 && law$upper < Inf)) return(Inf)
  if (inherits(law, "budget_law")) return(if (all(is.finite(c(law$lower, law$upper)))) Inf else bt_tail_index(law$budget$total))
  if (inherits(law, "structured_law")) return(if (bt_light_tails(law)) Inf else 0)
  .law_context(law)
  if (.law_improper(law)) return(0)
  heavy <- law$distribution %in% c("t", "cauchy", "invchi", "invgamma", "betaprime", "invmoment")
  if (!heavy || (law$upper < Inf && (law$lower > -Inf))) return(Inf)
  p <- law$parameters
  switch(law$distribution, cauchy = 1, invgamma = p$shape, betaprime = p$beta, p$df)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inverse conditional CDF
#'
#' Supplies prior quantiles to `bt_rng()`, displays and proposal widths.
#'
#' @section Model and estimand of a lower quantile:
#' For \eqn{0<p<1} return \eqn{\inf\{x:P(X\le x)\ge p\}}. At zero and one
#' return the effective lower and upper support bounds respectively.
#'
#' @section Derivation:
#' 1. A point always gives its location. For a continuous law invert
#'    `bt_cdf()`. With the notation of `.law_context()` the required
#'    base probabilities are
#'    \deqn{F(q)=F(L)+pZ,\qquad S(q)=S(U)+(1-p)Z.}
#' 2. `left` and `right` add those terms in logs. Pass the smaller log
#'    probability and its side to the registry inverse. At a nonlocal
#'    center the density vanishes, so return the location directly for
#'    \eqn{p=[1/2-F(L)]/Z} when the interval crosses it.
#' 3. Apply an increasing correlation map after inversion. For a mixture
#'    solve the full CDF with `.mixture_quantile()`.
#'
#' @section What must not change:
#' A finite overshoot is snapped to a bound only if both log tails agree
#' there within \eqn{10^{-10}}. Keep the leftmost solution across gaps.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-nonlocal-laws.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param law Proper prior.
#' @param p Requested probabilities.
#' @return One physical quantile per probability.
#' @name bt_quantile
#' @noRd
NULL

#' @rdname laws
#' @order 5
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent prior draws
#'
#' Simulates a proper scalar law or mixture for prior calculations.
#'
#' @section Model and estimand of prior simulation:
#' Generate `n` independent draws from the declared law including truncation.
#'
#' @section Derivation:
#' 1. For uniform \eqn{U} on \eqn{(0,1)}, \eqn{P(Q(U)\le x)=P(U\le F(x))=F(x)}.
#'    Pass `runif` draws to `bt_quantile()`. A point is constant.
#' 2. For a mixture sample `choice` with replacement using `probability`,
#'    then draw from each selected law at its original positions.
#'    Total probability gives \eqn{\sum_j\pi_j F_j(x)}.
#'
#' @section What must not change:
#' Choose a component afresh per draw. Keep the declared point mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `tests/testthat/test-component-law.R`
#'
#' @param law Proper prior.
#' @param n Number of draws.
#' @return A numeric vector of prior draws.
#' @name bt_rng
#' @noRd
NULL

#' @rdname laws
#' @order 3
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
# See `.correlation_law()` for the model and derivation.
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
# See `.correlation_law()` for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior on the physical correlation
#'
#' Maps a primitive prior for covariance declarations, likelihoods and bridges.
#'
#' @section Model and estimand of a correlation on its admissible interval:
#' For a primitive \eqn{Z} with the declared `base` law and minimum
#' \eqn{m<1}, Fisher specifies \eqn{Z=\mathrm{atanh}(\rho)}.
#' The bounded logit specifies \eqn{Z=\log[(\rho-m)/(1-\rho)]}.
#' We need the induced law of \eqn{\rho}.
#'
#' @section Derivation:
#' 1. Solving gives \eqn{\rho=\tanh Z} or
#'    \eqn{\rho=m+(1-m)\mathrm{logistic}(Z)}. Both increase, so map
#'    both bounds and all quantiles forward and evaluate the base CDF
#'    at the inverse. A mapped point retains its mass.
#' 2. Differentiating gives the density in `.law_log_density()`,
#'    \deqn{f_\rho(r)=f_Z(z(r))J(r),\qquad J(r)=\frac{1}{1-r^2}\quad\text{or}\quad\frac{1-m}{(r-m)(1-r)}.}
#'    For \eqn{m=-1} the logit equals \eqn{2\mathrm{atanh}(r)}.
#'    Near the midpoint use \eqn{2\mathrm{logistic}(z)-1=\tanh(z/2)}.
#' 3. For moments integrate \eqn{\rho(z)^k} against the normalized base
#'    density. Boundedness gives finite positive absolute moments.
#'
#' @section What must not change:
#' Use the actual admissible lower bound in the logit. A finite Fisher
#' endpoint retains its one-sided density. Reject a base law extending
#' outside the admissible range.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-covariance.R`, `tests/testthat/test-numerical-ownership.R`, `maths/checks/scalar-laws.wl`
#'
#' @param base Primitive prior.
#' @param link Fisher or bounded logit.
#' @param minimum Admissible lower correlation.
#' @return A mapped law or a point.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Normal-equivalent proposal width
#'
#' Sets a starting width for a slice update at a direct scalar site.
#'
#' @section Model and estimand of the scale matched by quartiles:
#' For a proper direct prior use the SD of a normal distribution with
#' the same interquartile range. Improper priors have no quartiles.
#' Their tuning rule is Not stated in the help.
#'
#' @section Derivation:
#' 1. Normal symmetry gives an interquartile range of \eqn{2s\Phi^{-1}(3/4)}.
#'    Thus `width` is \eqn{[Q(3/4)-Q(1/4)]/[2\Phi^{-1}(3/4)]}
#'    using `bt_quantile()`. For improper direct sites the starting step is one.
#'
#' @section What must not change:
#' This width exists for a Cauchy even though its SD does not. Fixed and
#' indirect bindings have no direct proposal width.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-laws.R`
#'
#' @param law Prior declaration.
#' @return A positive width or `NULL`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Initial values of stochastic prior nodes
#'
#' Translates physical starts for `bt_fit()`.
#'
#' @section Model and estimand of a start on the sampling scale:
#' For a deterministic map \eqn{X=g(Z)} and supplied physical start
#' \eqn{x}, initialize the independent stochastic source at \eqn{g^{-1}(x)}.
#'
#' @section Derivation:
#' 1. Exclude aliases and structured IDs. A gated `branch` needs a recorded
#'    Beta logit or exactly one registered direct site. Undo any correlation
#'    map first. A direct node keeps \eqn{x}, a Beta logit takes \eqn{\log[x/(1-x)]}.
#' 2. For ungated sources invert the assignments in `bt_law_jags()`.
#'    Use \eqn{1/x} for inverse gamma, \eqn{1/x^2} for inverse chi and
#'    \eqn{xb/(sa)} for beta prime with shapes \eqn{a,b} and scale \eqn{s}.
#'    Points, mixtures and signed radii have no independent scalar start here.
#'
#' @section What must not change:
#' Use strict interior values. Selecting a branch initializes its source
#' only. A deterministic start has no density Jacobian.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-backend-portability.R`, `tests/testthat/test-reliability-fixes.R`
#'
#' @param model Compiled model.
#' @param values Named physical starts.
#' @param branch Alternative or null for a gated start.
#' @return Named stochastic starts.
#' @name bt_initial
#' @noRd
NULL

#' Initialize physical scalar coordinates
#'
#' Resolve named model coordinates to their JAGS stochastic sources.
#' An inverse gamma uses a reciprocal variable, an inverse chi a precision,
#' a beta prime uses a scaled F variable and a transformed correlation
#' uses the corresponding link scale. Monitored sparse beta logits are
#' initialized by taking the log odds of the supplied probability.
#'
#' @param model A model declared with `bt_model` or `bt_regression`.
#' @param values Named numeric vector of values in the physical parameter units,
#'   strictly inside the support. Use independent scalar IDs. Aliases,
#'   joint priors and moment or inverse moment laws cannot be set this way.
#' @param branch Specify `"alternative"` or `"null"` for a gated
#'   direct scalar coordinate. This initializes the corresponding slab only.
#'
#' @returns A named list suitable for the `inits` argument of `bt_fit`.
#'
#' @examples
#' m <- bt_model("model { y ~ dnorm(0, 1/s^2) }",list(y=1),
#'               list(s=prior("invgamma",list(2,1))))
#' bt_initial(m,c(s=.5))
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

# See `.beta_logit_code()` for the model and derivation.
.sparse_beta <- function(law) {
  identical(law$distribution,"beta") && law$lower==0 && law$upper==1 &&
    min(law$parameters$alpha,law$parameters$beta) < .5
}

# The density of a Beta variable with a small shape is unbounded, that of its
# logit is log-concave. The distribution is in the BayesTools JAGS module.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Beta density on the logit scale
#'
#' Provides a primitive for `bt_model()` when an untruncated Beta shape
#' is below one half.
#'
#' @section Model and estimand of the sampled log odds:
#' For \eqn{P\sim\mathrm{Beta}(a,b)} sample \eqn{Z=\log[P/(1-P)]}
#' and expose \eqn{P=\mathrm{logistic}(Z)}.
#'
#' @section Derivation:
#' 1. Multiplying the Beta density by \eqn{dP/dZ=P(1-P)} increments
#'    both exponents. The `dbtbetalogit` node uses `alpha` and `beta` in
#'    \deqn{\log f_Z(z)=a\log P+b\log(1-P)-\log B(a,b).}
#' 2. Its second derivative is \eqn{-(a+b)P(1-P)}. The density is
#'    log-concave even when the Beta density diverges at an endpoint.
#'    For independent unit-rate Gamma draws of shapes \eqn{a,b}, the log
#'    ratio gives the same draw since their first share is Beta.
#'
#' @section What must not change:
#' Keep both shape increments and the beta constant. Preserve the logit
#' itself when the probability rounds to an endpoint.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-laws.R`, `maths/checks/scalar-laws.wl`
#'
#' @param node Primitive name.
#' @param law Untruncated Beta law.
#' @return A JAGS logit statement.
#' @noRd
.beta_logit_code <- function(node, law) {
  .law_context(law)
  .law_statement(node,"dbtbetalogit",c(law$parameters$alpha,law$parameters$beta))
}
