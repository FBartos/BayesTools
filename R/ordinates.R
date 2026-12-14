# Conditional marginal ordinates. Each selected row keeps its own nuisance
# state, including its branch, support and current target coordinate.
.ordinate_error <- function(message) {
  stop(errorCondition(message, class = c("bt_ordinate_error", "bt_error"), call = NULL))
}

bt_density_control <- function(method = "qCMDE", control = NULL) {
  if (!is.character(method) || length(method) != 1L || !method %in% c("qCMDE", "IWMDE")) {
    .ordinate_error("Select qCMDE or IWMDE.")
  }
  defaults <- list(samples = if (method == "IWMDE") 1000L else 500L,
                   target_relative_mcse = .05, n_points = 100L,
                   normalization_points = NULL, normalization_prob = .999, display_grid = "adaptive")
  if (length(control) || !is.null(control) && !is.list(control)) {
    if (!is.list(control) || is.null(names(control)) || anyDuplicated(names(control)) ||
        !all(names(control) %in% names(defaults))) {
      .ordinate_error("Supply distinct named density controls supported by this estimator.")
    }
    defaults[names(control)] <- control
  }
  for (key in c("samples", "n_points", "normalization_points")) {
    x <- defaults[[key]]
    if (key == "normalization_points" && is.null(x)) next
    if (key == "samples" && identical(x, Inf)) next
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) ||
        x < 20 || x != floor(x) || x >= .Machine$integer.max) {
      .ordinate_error(paste("Use an integer of at least 20 for", key))
    }
  }
  for (key in c("normalization_prob", "target_relative_mcse")) {
    x <- defaults[[key]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x > 1 ||
        (method == "qCMDE" && key == "normalization_prob" && x == 1)) {
      .ordinate_error(paste("Invalid probability or tolerance:", key))
    }
  }
  if (!is.character(defaults$display_grid) || length(defaults$display_grid) != 1L ||
      !defaults$display_grid %in% c("adaptive","uniform")) .ordinate_error("Invalid display_grid.")
  defaults
}

# One random permutation per eligible set, computed before inspecting
# ordinates. Repeated requests for more rows include earlier selections.
.ordinate_subset <- function(ids, budget) {
  if (budget >= length(ids)) return(seq_along(ids))
  previous <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  kinds <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kinds))
    if (is.null(previous)) {
      if (exists(".Random.seed", globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    } else assign(".Random.seed", previous, envir = globalenv())
  })
  key <- sum((as.double(ids) %% 104729) * (1 + seq_along(ids) %% 997))
  set.seed(as.integer(key %% (.Machine$integer.max - 1)) + 1L, kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  sort(sample.int(length(ids))[seq_len(budget)])
}

.log_normal_interval <- function(lo, hi, mu, sd) {
  use_right <- lo > mu
  a <- ifelse(use_right, (mu - hi) / sd, (lo - mu) / sd)
  b <- ifelse(use_right, (mu - lo) / sd, (hi - mu) / sd)
  result <- .law_logdiff(stats::pnorm(b, log.p = TRUE), stats::pnorm(a, log.p = TRUE))
  if (any(!is.finite(result))) .ordinate_error("The Gaussian support mass is numerically unresolved.")
  result
}

# The fitted proposal depends only on the nuisance chart. A rank-deficient
# predictor block has the same span as its independent QR columns.
.chen_weight <- function(x, nuisance, lo, hi) {
  type <- ifelse(is.finite(lo), 1L, 0L) + ifelse(is.finite(hi), 2L, 0L)
  log_w <- rep(-Inf, length(x))
  fallback <- 0L
  for (kind in unique(type)) {
    i <- which(type == kind)
    z <- x[i]
    jac <- 0
    if (kind == 1L) z <- z - lo[i]
    if (kind == 2L) z <- hi[i] - z
    if (kind == 3L) {
      # Map each interval to the real line with its own Jacobian.
      l <- z - lo[i]
      r <- hi[i] - z
      if (any(l <= 0 | r <= 0)) .ordinate_error("A bounded proposal needs interior draws.")
      z <- log(l) - log(r)
      jac <- log(hi[i] - lo[i]) - log(l) - log(r)
    }
    if (length(z) < 3L || !all(is.finite(z)) || stats::sd(z) <= 0) {
      .ordinate_error("Too few varying draws to estimate the IWMDE proposal.")
    }
    mu <- rep(mean(z), length(z))
    if (ncol(nuisance)) {
      predictors <- nuisance[i, , drop = FALSE]
      fit <- stats::lm.fit(cbind(1, predictors), z)
      if (fit$rank < length(i) - 1L && sum(fit$residuals^2) > 0) {
        mu <- fit$fitted.values
      } else {
        fallback <- fallback + 1L
      }
    }
    sd <- sqrt(sum((z - mu)^2) / (length(z) - 1))
    if (!is.finite(sd) || sd <= 0) .ordinate_error("Degenerate IWMDE proposal.")
    if (kind %in% c(1L, 2L)) {
      # Restrict the proposal, not the model, to the middle 95% of the
      # Gaussian law conditional on positive distance to its finite bound.
      log_tail <- stats::pnorm(0, mu, sd, lower.tail = FALSE, log.p = TRUE)
      lower <- stats::qnorm(log_tail + log(.975), mu, sd, lower.tail = FALSE, log.p = TRUE)
      upper <- stats::qnorm(log_tail + log(.025), mu, sd, lower.tail = FALSE, log.p = TRUE)
      if (any(!is.finite(lower) | !is.finite(upper) | lower < 0 | lower >= upper)) {
        .ordinate_error("The compact proposal interval cannot be resolved.")
      }
      included <- z >= lower & z <= upper
      p <- stats::dnorm(z, mu, sd, log = TRUE) - .log_normal_interval(lower, upper, mu, sd)
      p[!included] <- -Inf
    } else p <- stats::dnorm(z, mu, sd, log = TRUE) + jac
    log_w[i] <- p
  }
  list(log_weight = log_w, fallback = fallback)
}

# Normalize over the full support. A tangent chart keeps both infinite tails
# without clipping any parameter. Compare composite Gauss-Legendre rules with
# different resolutions and check concentration in the finest cells.
.ordinate_integrate <- function(log_q, rows, x, scale, lo, hi, control, chart) {
  n <- control$normalization_points
  if (is.null(n)) n <- 256L
  target <- 1 - control$normalization_prob
  if (target > 0) n <- max(n, min(1024, ceiling(8 / sqrt(target))))
  # Interior nodes avoid evaluating singular densities at a finite endpoint.
  off <- (1:7) / sqrt(4 * (1:7)^2 - 1)
  jacobi <- matrix(0, 8L, 8L)
  jacobi[cbind(1:7, 2:8)] <- off
  eig <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  nodes <- (eig$values + 1) / 2
  weights <- eig$vectors[1L, ]^2
  log_integral <- function(n_pts, r_rows, center, sc, l_b, u_b, use_chart, strict = TRUE) {
    panels <- ceiling(n_pts / length(nodes))
    grid <- as.numeric(outer(nodes, seq_len(panels) - 1L, "+")) / panels
    log_weight <- rep(log(weights) - log(panels), panels)
    n_pts <- length(grid)
    forward <- if (use_chart == "logistic") stats::plogis else atan
    lower <- forward((l_b - center) / sc)
    width <- forward((u_b - center) / sc) - lower
    top <- rep(-Inf, length(r_rows))
    total <- numeric(length(r_rows))
    block <- max(1L, floor(8192 / length(r_rows)))
    for (first in seq.int(1L, n_pts, by = block)) {
      cells <- seq.int(first, min(n_pts, first + block - 1L))
      u <- lower + outer(width, grid[cells])
      if (use_chart == "logistic") {
        point <- center + sc * stats::qlogis(u)
        jacobian <- -log(u) - log1p(-u)
      } else {
        point <- center + sc * tan(u)
        jacobian <- -2 * log(cos(u))
      }
      log_density <- log_q(rep(r_rows, times = length(cells)), as.numeric(point))
      dim(log_density) <- dim(point)
      terms <- sweep(log_density + log(width) + log(sc) + jacobian,
                     2L, log_weight[cells], "+")
      previous <- top
      top <- pmax(top, terms[cbind(seq_along(r_rows), max.col(terms, ties.method = "first"))])
      ok <- is.finite(top)
      if (any(ok)) {
        total[ok] <- total[ok] * exp(previous[ok] - top[ok]) +
          rowSums(exp(terms[ok, , drop = FALSE] - top[ok]))
      }
    }
    if (any(!is.finite(top) | !is.finite(total) | total <= 0)) {
      if (strict) .ordinate_error("Conditional density cannot be normalized on its support.")
      return(list(log_mass = rep(NA_real_, length(r_rows)), share = rep(Inf, length(r_rows))))
    }
    list(log_mass = top + log(total), share = 1 / total)
  }
  coarse <- log_integral(floor(n / 2), rows, x, scale, lo, hi, chart, strict = TRUE)
  fine <- log_integral(n, rows, x, scale, lo, hi, chart, strict = TRUE)
  relative <- abs(expm1(fine$log_mass - coarse$log_mass))
  relative[fine$share > .25] <- Inf
  # For bounded intervals whose sampled coordinate lies far from the mode
  # relative to the global scale, retry with an interval-centered logistic
  # chart and accept only when it strictly improves the stability estimate.
  retry <- which((!is.finite(relative) | relative > 1e-3) & is.finite(lo) & is.finite(hi))
  if (length(retry)) {
    mid <- 0.5 * (lo[retry] + hi[retry])
    span <- 0.25 * (hi[retry] - lo[retry])
    valid <- is.finite(mid) & is.finite(span) & span > 0
    retry <- retry[valid]
    if (length(retry)) {
      mid <- mid[valid]
      span <- span[valid]
      coarse_b <- log_integral(floor(n / 2), rows[retry], mid, span, lo[retry], hi[retry], "logistic", strict = FALSE)
      fine_b <- log_integral(n, rows[retry], mid, span, lo[retry], hi[retry], "logistic", strict = FALSE)
      rel_b <- abs(expm1(fine_b$log_mass - coarse_b$log_mass))
      rel_b[!is.finite(fine_b$log_mass) | !is.finite(coarse_b$log_mass) | fine_b$share > .25] <- Inf
      better <- is.finite(rel_b) & rel_b < relative[retry]
      if (any(better)) {
        fine$log_mass[retry[better]] <- fine_b$log_mass[better]
        relative[retry[better]] <- rel_b[better]
      }
    }
  }
  list(log_mass = fine$log_mass, error = relative, points = ceiling(n / length(nodes)) * length(nodes))
}

.ordinate_precision <- function(x, chain, expected) {
  average <- mean(x)
  if (average <= 0 || length(x) < 4L || !all(expected %in% chain)) {
    return(c(relative = NA_real_, ess = NA_real_))
  }
  by_chain <- split(x, chain)
  size <- max(2L, floor(sqrt(min(lengths(by_chain)))))
  count <- floor(lengths(by_chain) / size)
  if (any(count < 2)) return(c(relative = NA_real_, ess = NA_real_))
  # Partition each chain into nearly equal batches. Weight their means
  # by actual batch length so the final draws retain their influence.
  sums <- vapply(by_chain, function(z) {
    n <- length(z)
    k <- floor(n / size)
    group <- 1 + floor((seq_len(n) - 1) * k / n)
    totals <- rowsum(z - average, group, reorder = FALSE)
    sum(totals^2 / tabulate(group, nbins = k))
  }, numeric(1L))
  batch_variance <- sum(sums) / ((sum(count) - 1) * length(x))
  between <- .between_mean_variance(by_chain, average)
  mcse <- sqrt(max(batch_variance, between))
  variance <- stats::var(x)
  kish <- sum(x)^2 / sum(x^2)
  effective <- kish
  if (sqrt(variance) > 16 * .Machine$double.eps * average) {
    # Preserve the batch-adjusted weight ESS. Chain disagreement also
    # bounds the effective draws for the mean. This second estimate already
    # reflects the full variance of the weights, so apply it as a separate cap.
    effective <- kish / max(1, length(x) * batch_variance / variance)
    if (between > 0) effective <- min(effective, variance / between)
  }
  c(relative = mcse / average, ess = effective)
}

bt_ordinate <- function(x, at, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                        lower = -Inf, upper = Inf, chain = rep(1L, length(x)),
                        ids = seq_along(x), method = "qCMDE", control = NULL,
                        population = NULL, inverse = NULL, normalization_chart = "tangent") {
  control <- bt_density_control(method, control)
  if (!is.character(normalization_chart) || length(normalization_chart) != 1L ||
      !normalization_chart %in% c("tangent", "logistic")) .ordinate_error("Unknown normalization chart.")
  if (!is.null(inverse) && !is.function(inverse)) .ordinate_error("A coordinate inverse must be a function.")
  n <- length(x)
  vector <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) > 0L && all(is.finite(x))
  if (!vector(x) || !vector(at) || !vector(ids) || length(ids) != n ||
      anyDuplicated(ids) || any(ids != floor(ids)) || any(ids < 1) ||
      !vector(chain) || length(chain) != n) .ordinate_error("Invalid draw, chain or evaluation identities.")
  bounds <- function(y) {
    if (!is.numeric(y) || !is.null(dim(y)) || !length(y) %in% c(1L, n) || anyNA(y)) {
      .ordinate_error("Supply a scalar or one bound per draw.")
    }
    rep_len(y, n)
  }
  lower <- bounds(lower)
  upper <- bounds(upper)
  if (any(lower >= upper | x < lower | x > upper)) .ordinate_error("Draws do not satisfy declared support.")
  if (is.null(gaussian)) gaussian <- matrix(NA_real_, n, 2L)
  if (!is.matrix(gaussian) || !is.numeric(gaussian) || !all(dim(gaussian) == c(n, 2L))) {
    .ordinate_error("Provide two Gaussian columns, mean and SD, per draw.")
  }
  exact <- !is.na(gaussian[, 1L])
  if (any(is.nan(gaussian)) || any(exact != !is.na(gaussian[, 2L])) ||
      any(!is.finite(gaussian[exact, ])) || any(gaussian[exact, 2L] <= 0) ||
      (any(!exact) && !is.function(log_kernel))) .ordinate_error("Missing or invalid conditional row law.")
  if (is.null(nuisance)) nuisance <- matrix(numeric(), n, 0L)
  if (!is.matrix(nuisance) || !is.numeric(nuisance) || nrow(nuisance) != n ||
      any(!is.finite(nuisance))) .ordinate_error("Invalid nuisance matrix.")
  kernel <- function(row, value) {
    if (length(row) != length(value) || any(!is.finite(value))) .ordinate_error("Invalid candidate rows.")
    out <- rep(-Inf, length(value))
    ok <- value >= lower[row] & value <= upper[row]
    normal <- ok & exact[row]
    r <- row[normal]
    out[normal] <- stats::dnorm(value[normal], gaussian[r, 1L], gaussian[r, 2L], log = TRUE)
    other <- ok & !normal
    if (any(other)) {
      y <- log_kernel(row[other], value[other])
      if (!is.numeric(y) || length(y) != sum(other) || anyNA(y) || any(y == Inf)) {
        .ordinate_error("The model returned invalid log ordinates.")
      }
      out[other] <- y
    }
    out
  }
  rows <- .ordinate_subset(ids, control$samples)
  size <- length(rows)
  log_mass <- error <- numeric(size)
  closed <- exact[rows]
  if (any(closed)) {
    r <- rows[closed]
    log_mass[closed] <- .log_normal_interval(lower[r], upper[r], gaussian[r, 1L], gaussian[r, 2L])
  }
  points <- 0L
  if (any(!closed)) {
    r <- rows[!closed]
    scale <- stats::sd(x)
    if (!is.finite(scale) || scale <= 0) .ordinate_error("Continuous target has no usable spread.")
    normalized <- .ordinate_integrate(kernel, r, x[r], rep(scale, length(r)), lower[r], upper[r], control, normalization_chart)
    log_mass[!closed] <- normalized$log_mass
    error[!closed] <- normalized$error
    points <- normalized$points
  }
  fallback <- 0L
  if (method == "qCMDE") {
    adjustment <- -log_mass
    check <- max(error)
  } else {
    proposal <- .chen_weight(x, nuisance, lower, upper)
    fallback <- proposal$fallback
    baseline <- kernel(rows, x[rows])
    if (any(!is.finite(baseline))) .ordinate_error("Nonfinite sampled joint log density.")
    adjustment <- proposal$log_weight[rows] - baseline
    # The integral of each importance-weighted row equals w(x)/p(x|nuisance).
    # This is a separate reliability check. Do not normalize these contributions.
    check <- abs(mean(exp(adjustment + log_mass)) - 1)
  }
  mass <- 1
  mass_mcse <- 0
  scope <- "selected_continuous_rows_only"
  if (!is.null(population)) {
    if (!is.list(population) || !vector(population$chain) || !is.logical(population$active) ||
        length(population$chain) != length(population$active) || anyNA(population$active) ||
        sum(population$active) != n || any(population$chain[population$active] != chain)) {
      .ordinate_error("Inconsistent continuous and conditioned population identities.")
    }
    mass <- mean(population$active)
    if (mass < 1) {
      mass_mcse <- unname(.ordinate_precision(as.numeric(population$active),
        population$chain, unique(population$chain))["relative"])
      scope <- if (size == n) "complete_conditioned_chain" else "selected_active_rows_with_mass_bound"
    }
  }
  stats <- vapply(at, function(t) {
    # Normalize and fit importance weights on the supplied chart. Only
    # the evaluation coordinates require the inverse and its Jacobian.
    if (is.null(inverse)) {
      terms <- kernel(rows, rep(t, size)) + adjustment
    } else {
      map <- inverse(rows, rep(t, size))
      if (!is.list(map) || !is.numeric(map$value) || !is.numeric(map$log_jacobian) ||
          length(map$value) != size || length(map$log_jacobian) != size ||
          anyNA(map$log_jacobian) || any(map$log_jacobian == Inf)) {
        .ordinate_error("Invalid evaluation coordinates or unresolved density Jacobian.")
      }
      use <- is.finite(map$log_jacobian)
      terms <- rep(-Inf, size)
      if (any(use)) {
        terms[use] <- kernel(rows[use], map$value[use]) + adjustment[use] + map$log_jacobian[use]
      }
    }
    finite <- is.finite(terms)
    if (!any(finite)) {
      return(c(ordinate = 0, log_ordinate = -Inf, relative = NA_real_, ess = NA_real_,
               share = NA_real_, finite = 0, sampling = NA_real_, branch = NA_real_))
    }
    peak <- max(terms)
    scaled <- exp(terms - peak)
    log_value <- log(mass) + log(mean(scaled)) + peak
    precision <- .ordinate_precision(scaled, chain[rows], unique(chain))
    branch <- unname(precision["relative"])
    if (mass < 1 && size == n) {
      full <- numeric(length(population$active))
      full[population$active] <- scaled
      precision <- .ordinate_precision(full, population$chain, unique(population$chain))
    } else if (mass < 1) {
      precision["relative"] <- branch + mass_mcse
    }
    sampling <- if (size == n) 0 else sqrt((1 - size / n) * stats::var(scaled) / size) / mean(scaled)
    c(ordinate = exp(log_value), log_ordinate = log_value, precision,
      share = max(scaled) / sum(scaled), finite = sum(finite), sampling = sampling, branch = branch)
  }, numeric(8))
  list(values = unname(stats["ordinate", ]), log_values = unname(stats["log_ordinate", ]),
       active_mass = mass, active_mass_relative_mcse = mass_mcse, uncertainty_scope = scope,
       active_branch_relative_mcse = unname(stats["branch", ]),
       relative_mcse = unname(stats["relative", ]), ess = unname(stats["ess", ]),
       max_weight_share = unname(stats["share", ]), finite_terms = unname(stats["finite", ]),
       sampling_relative_mcse = unname(stats["sampling", ]), method = method, ids = ids[rows],
       normalization_relative_error = check, quadrature_relative_change = max(error),
       exact = all(closed), normalization_chart = normalization_chart, n_weight_fallbacks = fallback, normalization_points = points)
}

# Resolve the independent scalar coordinates of a functional without
# splitting an ordered total into fictitious independent increments.
bt_linear_coordinates <- function(model, weights) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  weights <- .fold_aliases(model,weights)
  w <- weights[weights != 0]
  if (!length(w)) .model_stop("The contrast is constant.", "BayesTools_linear_target_unavailable")
  ids <- names(w)
  groups <- model$groups[ids]
  priors <- model$priors[ids]
  nulls <- model$nulls[intersect(ids, names(model$nulls))]
  ordered <- list()
  scale_ids <- null_scale_ids <- character()
  multipliers <- null_multipliers <- numeric()
  for (unit in model$structured$units) {
    use <- intersect(unit$ids, ids)
    if (!length(use)) next
    law <- unit$law
    null <- isTRUE(unit$null)
    if (law$distribution == "regularized" && law$family == "ridge") {
      multiplier <- if (is.null(law$multiplier)) 1 else law$multiplier
      if (is.numeric(law$scale)) {
        reduced <- prior("normal", list(0, law$scale * multiplier))
        if (null) nulls[use] <- list(reduced) else priors[use] <- list(reduced)
        next
      }
      if (law$scale$distribution == "invchi" && law$scale$lower == 0 && law$scale$upper == Inf) {
        p <- law$scale$parameters
        reduced <- prior("t", list(0, p$scale * multiplier, p$df))
        monitor <- sprintf("regularization_scale[%d]", unit$owner)
        if (null) {
          nulls[use] <- list(reduced)
          null_scale_ids[use] <- monitor
          null_multipliers[use] <- multiplier
        } else {
          priors[use] <- list(reduced)
          scale_ids[use] <- monitor
          multipliers[use] <- multiplier
        }
        next
      }
    }
    if (law$distribution != "ordered") {
      if (null) next
      .model_stop("A shared or local random scale needs a joint prior calculation.",
                  "BayesTools_linear_target_unavailable")
    }
    multiplier <- .ordered_weights(unit, w)
    if (length(multiplier) != 1L) {
      .model_stop("This ordered contrast depends on the random allocation. Test the total or specify fixed shares.",
                  "BayesTools_linear_target_unavailable")
    }
    id <- unit$total
    ordered[[id]] <- unit
    # Keep the original term's inclusion event even at a fixed zero share.
    # The null in an ordered block is structurally zero when it exists.
    w <- w[!names(w) %in% use]
    w[id] <- multiplier
    groups[id] <- groups[[use[1L]]]
    priors[[id]] <- if (multiplier == 0) prior("point", list(0)) else law$total
    nulls[[id]] <- nulls[[use[1L]]]
  }
  ids <- names(w)
  list(weights = w, groups = groups[ids], priors = priors[ids],
       nulls = nulls[intersect(ids, names(nulls))], ordered = ordered,
       scale_ids = scale_ids, multipliers = multipliers,
       null_scale_ids = null_scale_ids, null_multipliers = null_multipliers)
}

# Uniform interface to density, both strict tails and the point mass.
# Thresholds may be vectorized for integration over another coordinate.
bt_law_probability <- function(law, at, scale = 1, offset = 0) {
  if (inherits(law,"bt_mixture")) {
    components <- lapply(law$laws,bt_law_probability,at=at,scale=scale,offset=offset)
    return(setNames(lapply(names(components[[1L]]),function(field) {
      Reduce(`+`,Map(function(part,w) w*part[[field]],components,law$probability))
    }),names(components[[1L]])))
  }
  context <- .law_context(law)
  if (!is.numeric(at) || !length(at) || anyNA(at) || !.law_scalar(scale) || !.law_scalar(offset)) {
    .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
  }
  if (context$point || scale == 0) {
    value <- if (scale == 0) offset else offset + scale * law$lower
    return(list(density = numeric(length(at)), below = as.numeric(value < at),
                above = as.numeric(value > at), atom = as.numeric(value == at)))
  }
  from <- (at - offset) / scale
  density <- exp(.law_log_density(context, from) - log(abs(scale)))
  left <- as.numeric(from >= law$upper)
  right <- as.numeric(from <= law$lower)
  inside <- from > law$lower & from < law$upper
  if (any(inside)) {
    z <- from[inside]
    if (!is.null(context$map)) {
      z <- .correlation_inverse(context$map, z)
      context <- context$base
    }
    lower <- .law_tail(context$spec, context$p, z, TRUE)
    upper <- .law_tail(context$spec, context$p, z, FALSE)
    left[inside] <- exp(.law_logdiff(lower, context$left) - context$log_mass)
    right[inside] <- exp(.law_logdiff(upper, context$right) - context$log_mass)
    if (any(!is.finite(left + right) | abs(left + right - 1) > 1e-8)) {
      .ordinate_error("The prior tail probabilities cannot be resolved.")
    }
  }
  list(density = density, below = if (scale > 0) left else right,
       above = if (scale > 0) right else left, atom = numeric(length(at)))
}

# Integrate the wider law analytically conditional on the narrower one.
# Splitting the quantile integral at support changes also handles bounded
# prior densities with a jump at an endpoint.
.convolve_pair <- function(laws, w, at) {
  span <- vapply(laws, function(law) diff(bt_quantile(law, c(.1, .9))), 0)
  large <- which.max(abs(w) * span)
  small <- 3L - large
  selected <- laws[[large]]
  mixture <- laws[[small]]
  breaks <- (at - w[large] * c(selected$lower, selected$upper)) / w[small]
  if (any(!is.finite(breaks) & !is.infinite(breaks))) .ordinate_error("Invalid integration boundary.")
  cuts <- sort(unique(c(0, 1, bt_cdf(mixture, breaks))))
  moment <- function(key) {
    f <- function(u) {
      y <- at - w[small] * bt_quantile(mixture, u)
      bt_law_probability(selected, y, w[large])[[key]]
    }
    sum(vapply(seq_len(length(cuts) - 1L), function(i) {
      out <- tryCatch(stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-7, abs.tol = 1e-12),
                      error = function(e) .ordinate_error("The prior convolution could not be resolved."))
      out$value
    }, 0))
  }
  c(density = moment("density"), below = moment("below"), above = moment("above"), atom = 0)
}

# Evaluate the mixed prior on its actual support. A sign reversal changes
# the tail, a scale change changes the density, and neither changes atom mass.
bt_linear_probability <- function(model, weights, at, conditional = TRUE, event = NULL) {
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Expected a finite threshold.")
  states <- .linear_states(model, weights, conditional, event)
  chart <- bt_linear_coordinates(model, states$weights)
  w <- chart$weights
  ids <- names(w)
  component <- function(j) {
    on <- states$open[j, chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    evaluate <- function(laws) {
      if (any(vapply(laws, inherits, logical(1), "structured_law"))) {
        .model_stop("The null shrinkage law needs a joint prior calculation.",
                    "BayesTools_linear_target_unavailable")
      }
      fixed <- vapply(laws, function(law) law$distribution == "point", logical(1))
      offset <- sum(w[fixed] * vapply(laws[fixed], function(law) law$parameters$location, numeric(1)))
      if (all(fixed)) {
        return(c(density = 0, below = as.numeric(offset < at), above = as.numeric(offset > at),
                 atom = as.numeric(offset == at)))
      }
      laws <- laws[!fixed]
      active <- w[!fixed]
      # A single random scale shared by several normal coefficients yields
      # one Student t projection. Combining independent t draws here would
      # destroy the induced dependence.
      keys <- names(active)
      owners <- chart$scale_ids[keys]
      null <- !on[!fixed]
      owners[null] <- chart$null_scale_ids[keys[null]]
      gaussian <- vapply(laws, function(law) law$distribution == "normal" &&
        law$lower == -Inf && law$upper == Inf, logical(1))
      owners[gaussian] <- "gaussian"
      for (owner in unique(owners[!is.na(owners)])) {
        group <- which(owners == owner)
        if (length(group) == 1L) next
        index <- group[1L]
        if (owner == "gaussian") {
          mu <- vapply(laws[group], function(law) law$parameters$mean, 0)
          sd <- vapply(laws[group], function(law) law$parameters$sd, 0)
          reduced <- prior("normal", list(sum(active[group] * mu), sqrt(sum((active[group] * sd)^2))))
        } else {
          sd <- vapply(laws[group], function(law) law$parameters$scale, 0)
          reduced <- prior("t", list(0, sqrt(sum((active[group] * sd)^2)), laws[[index]]$parameters$df))
        }
        laws[[index]] <- reduced
        active[index] <- 1
        active[group[-1L]] <- 0
      }
      laws <- laws[active != 0]
      active <- active[active != 0]
      if (length(laws) == 1L) {
        return(unlist(bt_law_probability(laws[[1L]], at, unname(active), offset), use.names = TRUE))
      }
      if (length(laws) == 2L) return(.convolve_pair(laws, active, at - offset))
      .model_stop("This combination requires a higher-dimensional prior integral.",
                  "BayesTools_linear_target_unavailable")
    }
    Reduce(`+`,lapply(bt_components(laws),function(case) case$probability*evaluate(case$laws)))
  }
  values <- vapply(seq_len(nrow(states$open)), component, numeric(4))
  as.list(drop(values %*% states$probability))
}
