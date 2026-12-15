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
  log_integral <- function(n) {
    panels <- ceiling(n / length(nodes))
    grid <- as.numeric(outer(nodes, seq_len(panels) - 1L, "+")) / panels
    log_weight <- rep(log(weights) - log(panels), panels)
    n <- length(grid)
    forward <- if (chart == "logistic") stats::plogis else atan
    lower <- forward((lo - x) / scale)
    width <- forward((hi - x) / scale) - lower
    top <- rep(-Inf, length(rows))
    total <- numeric(length(rows))
    block <- max(1L, floor(8192 / length(rows)))
    for (first in seq.int(1L, n, by = block)) {
      cells <- seq.int(first, min(n, first + block - 1L))
      u <- lower + outer(width, grid[cells])
      if (chart == "logistic") {
        point <- x + scale * stats::qlogis(u)
        jacobian <- -log(u) - log1p(-u)
      } else {
        point <- x + scale * tan(u)
        jacobian <- -2 * log(cos(u))
      }
      log_density <- log_q(rep(rows, times = length(cells)), as.numeric(point))
      dim(log_density) <- dim(point)
      terms <- sweep(log_density + log(width) + log(scale) + jacobian,
                     2L, log_weight[cells], "+")
      previous <- top
      top <- pmax(top, terms[cbind(seq_along(rows), max.col(terms, ties.method = "first"))])
      ok <- is.finite(top)
      if (any(ok)) {
        total[ok] <- total[ok] * exp(previous[ok] - top[ok]) +
          rowSums(exp(terms[ok, , drop = FALSE] - top[ok]))
      }
    }
    if (any(!is.finite(top) | !is.finite(total) | total <= 0)) {
      .ordinate_error("Conditional density cannot be normalized on its support.")
    }
    list(log_mass = top + log(total), share = 1 / total)
  }
  coarse <- log_integral(floor(n / 2))
  fine <- log_integral(n)
  relative <- abs(expm1(fine$log_mass - coarse$log_mass))
  relative[fine$share > .25] <- Inf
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
        if (!is.null(map$log_kernel)) {
          lk <- map$log_kernel
          if (!is.numeric(lk) || length(lk) != size || anyNA(lk[use]) || any(lk[use] == Inf)) {
            .ordinate_error("Invalid inverse log kernel values.")
          }
          terms[use] <- lk[use] + adjustment[use] + map$log_jacobian[use]
        } else {
          terms[use] <- kernel(rows[use], map$value[use]) + adjustment[use] + map$log_jacobian[use]
        }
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

.parse_weight_err <- function(model, weights, weight_err) {
  if (is.null(weight_err)) return(NULL)
  nms_w <- names(weights)
  we <- setNames(replicate(length(weights), numeric(0), simplify = FALSE), nms_w)
  if (is.numeric(weight_err)) {
    if (!is.null(dim(weight_err)) || any(!is.finite(weight_err)) ||
        (length(weight_err) && (!.valid_ids(names(weight_err)) || !all(names(weight_err) %in% names(model$priors))))) {
      .ordinate_error("Provide finite weight_err values on declared coordinates.")
    }
    if (length(weight_err)) {
      extra <- setdiff(names(weight_err), nms_w)
      if (length(extra) && any(weight_err[extra] != 0)) {
        .ordinate_error("Provide weight_err only on declared contrast coordinates.")
      }
      for (nm in intersect(names(weight_err), nms_w)) {
        v <- unname(weight_err[[nm]])
        if (v != 0) we[[nm]] <- v
      }
    }
    return(we)
  }
  if (is.list(weight_err)) {
    if (length(weight_err) && (!.valid_ids(names(weight_err)) || !all(names(weight_err) %in% names(model$priors)))) {
      .ordinate_error("Provide finite weight_err values on declared coordinates.")
    }
    for (nm in names(weight_err)) {
      v <- weight_err[[nm]]
      if (!is.numeric(v) || !is.null(dim(v)) || any(!is.finite(v))) {
        .ordinate_error("Provide finite weight_err values on declared coordinates.")
      }
      v <- unname(as.numeric(v[v != 0]))
      if (!nm %in% nms_w) {
        if (length(v)) .ordinate_error("Provide weight_err only on declared contrast coordinates.")
        next
      }
      if (length(v)) we[[nm]] <- v
    }
    return(we)
  }
  .ordinate_error("Provide finite weight_err values on declared coordinates.")
}

.fold_aliases_exp <- function(model, weights, we = NULL) {
  if (is.null(we) || !length(model$aliases)) {
    return(list(weights = .fold_aliases(model, weights), weight_err = we))
  }
  w <- weights
  for (key in intersect(names(w), names(model$aliases))) {
    owner <- model$aliases[[key]]
    if (owner %in% names(w)) {
      vals <- c(w[[owner]], we[[owner]], w[[key]], we[[key]])
      e <- .exact_sum_prods_exp(rep(1, length(vals)), vals)
      w[[owner]] <- e[length(e)]
      we[[owner]] <- if (length(e) > 1L) e[-length(e)] else numeric(0)
      w[[key]] <- 0
      we[[key]] <- numeric(0)
    } else {
      idx <- match(key, names(w))
      names(w)[idx] <- owner
      names(we)[idx] <- owner
    }
  }
  if (!all(is.finite(w))) .model_stop("The combined weight cannot be represented.")
  list(weights = w, weight_err = we)
}

# Resolve the independent scalar coordinates of a functional without
# splitting an ordered total into fictitious independent increments.
bt_linear_coordinates <- function(model, weights, weight_err = NULL) {
  if (!inherits(model, "bt_model") || !is.numeric(weights) || !.valid_ids(names(weights)) ||
      !all(names(weights) %in% names(model$priors)) || any(!is.finite(weights))) {
    .model_stop("Use one weight per declared coefficient.")
  }
  we <- .parse_weight_err(model, weights, weight_err)
  folded <- .fold_aliases_exp(model, weights, we)
  weights <- folded$weights
  we <- folded$weight_err
  nz <- weights != 0 | (if (is.null(we)) FALSE else lengths(we) > 0L)
  w <- weights[nz]
  if (!is.null(we)) we <- we[nz]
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
    e_ord <- .ordered_weights_exp(unit, w, we)
    if (is.null(e_ord)) {
      .model_stop("This ordered contrast depends on the random allocation. Test the total or specify fixed shares.",
                  "BayesTools_linear_target_unavailable")
    }
    multiplier <- e_ord[length(e_ord)]
    multiplier_err <- if (length(e_ord) > 1L) e_ord[-length(e_ord)] else numeric(0)
    id <- unit$total
    ordered[[id]] <- unit
    # Keep the original term's inclusion event even at a fixed zero share.
    # The null in an ordered block is structurally zero when it exists.
    w <- w[!names(w) %in% use]
    w[id] <- multiplier
    if (!is.null(we) || length(multiplier_err)) {
      if (is.null(we)) we <- setNames(replicate(length(w), numeric(0), simplify = FALSE), names(w))
      we <- we[!names(we) %in% use]
      we[[id]] <- multiplier_err
    }
    groups[id] <- groups[[use[1L]]]
    priors[[id]] <- if (multiplier == 0 && !length(multiplier_err)) prior("point", list(0)) else law$total
    nulls[[id]] <- nulls[[use[1L]]]
  }
  ids <- names(w)
  has_we <- !is.null(we) && any(lengths(we) > 0L)
  list(weights = w, weight_err = if (has_we) we[ids] else NULL,
       groups = groups[ids], priors = priors[ids],
       nulls = nulls[intersect(ids, names(nulls))], ordered = ordered,
       scale_ids = scale_ids, multipliers = multipliers,
       null_scale_ids = null_scale_ids, null_multipliers = null_multipliers)
}

.parse_offset <- function(offset) {
  if (is.list(offset)) {
    nms <- names(offset)
    if (is.null(nms) || length(nms) != 2L || anyDuplicated(nms) || !setequal(nms, c("w", "x"))) {
      .ordinate_error("Provide finite offset terms.")
    }
    w <- offset[["w", exact = TRUE]]
    x <- offset[["x", exact = TRUE]]
    if (!is.numeric(w) || !is.numeric(x) || !is.null(dim(w)) || !is.null(dim(x)) ||
        length(w) != length(x) || any(!is.finite(w)) || any(!is.finite(x))) {
      .ordinate_error("Provide finite offset terms.")
    }
    keep <- w != 0 & x != 0
    return(list(w = unname(as.numeric(w[keep])), x = unname(as.numeric(x[keep]))))
  }
  if (!is.numeric(offset) || !length(offset) || !is.null(dim(offset)) || any(!is.finite(offset))) {
    .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
  }
  keep <- offset != 0
  list(w = rep(1, sum(keep)), x = unname(as.numeric(offset[keep])))
}

.parse_scale <- function(scale) {
  if (is.list(scale)) {
    nms <- names(scale)
    if (is.null(nms) || length(nms) != 2L || anyDuplicated(nms) || !setequal(nms, c("w", "x"))) {
      .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
    }
    w <- scale[["w", exact = TRUE]]
    x <- scale[["x", exact = TRUE]]
    if (!is.numeric(w) || !is.numeric(x) || !is.null(dim(w)) || !is.null(dim(x)) ||
        length(w) != length(x) || any(!is.finite(w)) || any(!is.finite(x))) {
      .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
    }
    e <- .exact_sum_prods_exp(w, x)
    if (any(!is.finite(e))) {
      .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
    }
    return(e)
  }
  if (!.law_scalar(scale)) {
    .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
  }
  unname(as.numeric(scale))
}

# Raw CDF and density on interior unscaled points (scale = 1, offset = 0).
.law_prob_raw <- function(law, context, x) {
  density <- exp(.law_log_density(context, x))
  left <- as.numeric(x >= law$upper)
  right <- as.numeric(x <= law$lower)
  inside <- x > law$lower & x < law$upper
  if (any(inside)) {
    z <- x[inside]
    if (!is.null(context$map)) {
      z <- .correlation_inverse(context$map, z)
      z <- pmin(context$map$base$upper, pmax(context$map$base$lower, z))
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
  list(density = density, below = left, above = right, atom = numeric(length(x)))
}

# Uniform interface to density, both strict tails and the point mass.
# Preserves exact affine endpoint residuals via expansion arithmetic for both
# direct scalar calls and model-based single-law evaluations.
bt_law_probability <- function(law, at, scale = 1, offset = 0) {
  if (inherits(law, "bt_mixture")) {
    components <- lapply(law$laws, bt_law_probability, at = at, scale = scale, offset = offset)
    return(setNames(lapply(names(components[[1L]]), function(field) {
      Reduce(`+`, Map(function(part, w) w * part[[field]], components, law$probability))
    }), names(components[[1L]])))
  }
  if (!is.numeric(at) || !length(at) || anyNA(at)) {
    .ordinate_error("Provide numeric thresholds, a finite multiplier and a finite offset.")
  }
  sc <- .parse_scale(scale)
  off <- .parse_offset(offset)
  s_hi <- sc[length(sc)]
  s_err <- if (length(sc) > 1L) sc[-length(sc)] else numeric(0)
  .single_law_probability(law, s_hi, at, off$w, off$x, scale_err = s_err)
}

.conv_gl_rule <- function(n) {
  j <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  eig <- eigen(J + t(J), symmetric = TRUE)
  list(x = (eig$values + 1) / 2, w = eig$vectors[1L, ]^2)
}

.conv_end_order <- function(law, side) {
  if (identical(law$distribution, "beta")) {
    if (identical(side, "lower") && law$lower == 0) return(law$parameters$alpha)
    if (identical(side, "upper") && law$upper == 1) return(law$parameters$beta)
  }
  if (identical(law$distribution, "gamma") && identical(side, "lower") && law$lower == 0) {
    return(law$parameters$shape)
  }
  1
}

.corr_map_coords <- function(law, ctx, x, d_lo, d_hi) {
  map <- ctx$map
  lo_nat <- if (map$link == "fisher_z") -1 else map$minimum
  span_nat <- 1 - lo_nat
  x_clamped <- pmin(law$upper, pmax(law$lower, x))
  in_sup <- is.finite(d_lo) & is.finite(d_hi) & d_lo >= 0 & d_hi >= 0
  delta_lo <- if (law$lower == lo_nat) d_lo else (law$lower - lo_nat) + d_lo
  delta_hi <- if (law$upper == 1) d_hi else (1 - law$upper) + d_hi
  near_hi <- in_sup & delta_hi > 0 & delta_hi < 0.25 * span_nat
  if (any(near_hi)) delta_lo[near_hi] <- span_nat - delta_hi[near_hi]
  near_lo <- in_sup & delta_lo > 0 & delta_lo < 0.25 * span_nat & !near_hi
  if (any(near_lo)) delta_hi[near_lo] <- span_nat - delta_lo[near_lo]
  n <- length(x_clamped)
  z <- rep(NA_real_, n)
  log_jac <- rep(-Inf, n)
  ok <- in_sup & is.finite(delta_lo) & is.finite(delta_hi) & delta_lo > 0 & delta_hi > 0
  if (any(ok)) {
    if (map$link == "fisher_z") {
      mid <- ok & delta_lo >= 0.5 & delta_hi >= 0.5
      edge <- ok & !mid
      if (any(mid)) {
        z[mid] <- atanh(x_clamped[mid])
        log_jac[mid] <- -log1p(-x_clamped[mid]^2)
      }
      if (any(edge)) {
        z[edge] <- 0.5 * (log(delta_lo[edge]) - log(delta_hi[edge]))
        log_jac[edge] <- -log(delta_lo[edge]) - log(delta_hi[edge])
      }
    } else {
      mid <- ok & delta_lo >= 0.25 * span_nat & delta_hi >= 0.25 * span_nat
      edge <- ok & !mid
      if (any(mid)) z[mid] <- .correlation_inverse(map, x_clamped[mid])
      if (any(edge)) z[edge] <- log(delta_lo[edge]) - log(delta_hi[edge])
      log_jac[ok] <- log(span_nat) - log(delta_lo[ok]) - log(delta_hi[ok])
    }
  }
  d_lo_base <- if (is.finite(map$base$lower)) {
    out <- rep(0, n)
    if (law$lower > lo_nat) {
      L <- law$lower
      near_L <- ok & d_lo < 0.25 * min(1 - L, L - lo_nat)
      far_L <- ok & !near_L
      if (any(near_L)) {
        dl <- d_lo[near_L]
        out[near_L] <- if (map$link == "fisher_z") {
          atanh(dl / (1 - L * (L + dl)))
        } else {
          log1p(dl / (L - lo_nat)) - log1p(-dl / (1 - L))
        }
        z[near_L] <- map$base$lower + out[near_L]
      }
      if (any(far_L)) out[far_L] <- pmax(0, z[far_L] - map$base$lower)
    } else if (any(ok)) {
      out[ok] <- pmax(0, z[ok] - map$base$lower)
    }
    out
  } else rep(Inf, n)
  d_hi_base <- if (is.finite(map$base$upper)) {
    out <- rep(0, n)
    if (law$upper < 1) {
      U <- law$upper
      near_U <- ok & d_hi < 0.25 * min(1 - U, U - lo_nat)
      far_U <- ok & !near_U
      if (any(near_U)) {
        dh <- d_hi[near_U]
        out[near_U] <- if (map$link == "fisher_z") {
          atanh(dh / (1 - U * (U - dh)))
        } else {
          log1p(dh / (1 - U)) - log1p(-dh / (U - lo_nat))
        }
        z[near_U] <- map$base$upper - out[near_U]
      }
      if (any(far_U)) out[far_U] <- pmax(0, map$base$upper - z[far_U])
    } else if (any(ok)) {
      out[ok] <- pmax(0, map$base$upper - z[ok])
    }
    out
  } else rep(Inf, n)
  list(ok = ok, z = z, log_jac = log_jac, d_lo = d_lo_base, d_hi = d_hi_base)
}

.conv_log_density <- function(law, ctx, x, d_lo, d_hi) {
  if (!is.null(ctx$map)) {
    cm <- .corr_map_coords(law, ctx, x, d_lo, d_hi)
    ld <- rep(-Inf, length(x))
    if (any(cm$ok)) {
      idx <- which(cm$ok)
      ld[idx] <- .conv_log_density(ctx$map$base, ctx$base, cm$z[idx], cm$d_lo[idx], cm$d_hi[idx]) + cm$log_jac[idx]
    }
    return(ld)
  }
  x_clamped <- pmin(law$upper, pmax(law$lower, x))
  # At zero endpoints, 0 + d_lo and 0 - d_hi suffer no cancellation in IEEE-754.
  if (is.finite(law$lower) && law$lower == 0) {
    use_z <- is.finite(d_lo) & d_lo > 0
    if (any(use_z)) x_clamped[use_z] <- pmin(law$upper, d_lo[use_z])
  } else if (is.finite(law$upper) && law$upper == 0) {
    use_z <- is.finite(d_hi) & d_hi > 0
    if (any(use_z)) x_clamped[use_z] <- pmax(law$lower, -d_hi[use_z])
  }
  ld <- .law_log_density(ctx, x_clamped)
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    c0 <- -lbeta(a, b) - ctx$log_mass
    d_L <- law$lower
    d_U <- 1 - law$upper
    if (d_L < 1e-3) {
      d_x <- d_L + d_lo
      use <- is.finite(d_lo) & d_lo > 0 & d_x > 0 & d_x < 1e-3
      if (any(use)) ld[use] <- c0 + (a - 1) * log(d_x[use]) + (b - 1) * log1p(-d_x[use])
    }
    if (d_U < 1e-3) {
      d_x <- d_U + d_hi
      use <- is.finite(d_hi) & d_hi > 0 & d_x > 0 & d_x < 1e-3
      if (any(use)) ld[use] <- c0 + (a - 1) * log1p(-d_x[use]) + (b - 1) * log(d_x[use])
    }
  } else if (identical(law$distribution, "gamma") && law$lower == 0) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    c0 <- a * log(rate) - lgamma(a) - ctx$log_mass
    use <- is.finite(d_lo) & d_lo > 0
    if (any(use)) ld[use] <- c0 + (a - 1) * log(d_lo[use]) - rate * d_lo[use]
  }
  ld
}

.conv_law_tails <- function(law, ctx, x, scale, d_lo, d_hi) {
  if (!is.null(ctx$map)) {
    cm <- .corr_map_coords(law, ctx, x, d_lo, d_hi)
    left <- as.numeric(d_hi <= 0)
    right <- as.numeric(d_lo <= 0)
    if (any(cm$ok)) {
      idx <- which(cm$ok)
      tb <- .conv_law_tails(ctx$map$base, ctx$base, cm$z[idx], 1, cm$d_lo[idx], cm$d_hi[idx])
      left[idx] <- tb$below
      right[idx] <- tb$above
    }
    return(list(below = if (scale > 0) left else right, above = if (scale > 0) right else left))
  }
  x_clamped <- pmin(law$upper, pmax(law$lower, x))
  # At zero endpoints, 0 + d_lo and 0 - d_hi suffer no cancellation in IEEE-754.
  if (is.finite(law$lower) && law$lower == 0) {
    fix_zero <- is.finite(d_lo) & d_lo > 0
    if (any(fix_zero)) x_clamped[fix_zero] <- pmin(law$upper, d_lo[fix_zero])
  } else if (is.finite(law$upper) && law$upper == 0) {
    fix_zero <- is.finite(d_hi) & d_hi > 0
    if (any(fix_zero)) x_clamped[fix_zero] <- pmax(law$lower, -d_hi[fix_zero])
  }
  p0 <- .law_prob_raw(law, ctx, x_clamped)
  left <- p0$below
  right <- p0$above
  span_l <- law$upper - law$lower
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    mass_inv <- exp(-ctx$log_mass)
    d_L <- law$lower
    d_U <- 1 - law$upper
    if (d_L == 0) {
      use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * span_l | x <= 0)
      if (any(use)) {
        lp <- stats::pbeta(d_lo[use], a, b, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
        left[use] <- pmin(1, exp(lp))
        right[use] <- pmax(0, -expm1(pmin(0, lp)))
      }
    } else {
      use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * span_l | x <= d_L)
      if (any(use)) {
        dl_u <- d_lo[use]
        ld_l <- .law_log_density(ctx, d_L)
        tiny <- dl_u < 1e-7 * min(d_L, 1 - d_L)
        if (any(tiny)) {
          x_t <- pmin(law$upper, d_L + dl_u[tiny])
          ld_t <- .law_log_density(ctx, x_t)
          bad_t <- !is.finite(ld_l) | !is.finite(ld_t) | abs(ld_t - ld_l) > 1e-4
          if (any(bad_t)) tiny[which(tiny)[bad_t]] <- FALSE
        }
        tiny <- tiny | dl_u < 1e-12 * d_L
        p_sub <- numeric(length(dl_u))
        if (any(tiny)) {
          ld_mid <- rep(ld_l, sum(tiny))
          mid_x <- d_L + 0.5 * dl_u[tiny]
          mid_ok <- mid_x > d_L & mid_x < law$upper
          if (any(mid_ok)) {
            ld_m <- .law_log_density(ctx, mid_x[mid_ok])
            fin_m <- is.finite(ld_m) & abs(ld_m - ld_l) <= 1e-4
            if (any(fin_m)) ld_mid[which(mid_ok)[fin_m]] <- ld_m[fin_m]
          }
          p_sub[tiny] <- pmin(1, exp(ld_mid + log(dl_u[tiny])))
        }
        if (any(!tiny)) {
          p_base <- stats::pbeta(d_L, a, b)
          diff_p <- if (p_base > 0.5) {
            stats::pbeta(d_L, a, b, lower.tail = FALSE) -
              stats::pbeta(d_L + dl_u[!tiny], a, b, lower.tail = FALSE)
          } else {
            stats::pbeta(d_L + dl_u[!tiny], a, b) - p_base
          }
          p_sub[!tiny] <- pmin(1, pmax(0, diff_p * mass_inv))
        }
        left[use] <- p_sub
        right[use] <- pmax(0, 1 - p_sub)
      }
    }
    if (d_U == 0) {
      use <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-6 * span_l | x >= 1)
      if (any(use)) {
        lp <- stats::pbeta(d_hi[use], b, a, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
        right[use] <- pmin(1, exp(lp))
        left[use] <- pmax(0, -expm1(pmin(0, lp)))
      }
    } else {
      use <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-6 * span_l | x >= law$upper)
      if (any(use)) {
        dh_u <- d_hi[use]
        ld_u <- .law_log_density(ctx, law$upper)
        tiny <- dh_u < 1e-7 * min(d_U, 1 - d_U)
        if (any(tiny)) {
          x_t <- pmax(law$lower, law$upper - dh_u[tiny])
          ld_t <- .law_log_density(ctx, x_t)
          bad_t <- !is.finite(ld_u) | !is.finite(ld_t) | abs(ld_t - ld_u) > 1e-4
          if (any(bad_t)) tiny[which(tiny)[bad_t]] <- FALSE
        }
        tiny <- tiny | dh_u < 1e-12 * d_U
        p_sub <- numeric(length(dh_u))
        if (any(tiny)) {
          ld_mid <- rep(ld_u, sum(tiny))
          mid_x <- law$upper - 0.5 * dh_u[tiny]
          mid_ok <- mid_x > law$lower & mid_x < law$upper
          if (any(mid_ok)) {
            ld_m <- .law_log_density(ctx, mid_x[mid_ok])
            fin_m <- is.finite(ld_m) & abs(ld_m - ld_u) <= 1e-4
            if (any(fin_m)) ld_mid[which(mid_ok)[fin_m]] <- ld_m[fin_m]
          }
          p_sub[tiny] <- pmin(1, exp(ld_mid + log(dh_u[tiny])))
        }
        if (any(!tiny)) {
          p_base <- stats::pbeta(d_U, b, a)
          diff_p <- if (p_base > 0.5) {
            stats::pbeta(d_U, b, a, lower.tail = FALSE) -
              stats::pbeta(d_U + dh_u[!tiny], b, a, lower.tail = FALSE)
          } else {
            stats::pbeta(d_U + dh_u[!tiny], b, a) - p_base
          }
          p_sub[!tiny] <- pmin(1, pmax(0, diff_p * mass_inv))
        }
        right[use] <- p_sub
        left[use] <- pmax(0, 1 - p_sub)
      }
    }
  } else if (identical(law$distribution, "gamma")) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    if (law$lower == 0) {
      use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * min(1 / rate, law$upper) | x <= 0)
      if (any(use)) {
        lp <- stats::pgamma(d_lo[use], a, rate = rate, lower.tail = TRUE, log.p = TRUE) - ctx$log_mass
        left[use] <- pmin(1, exp(lp))
        right[use] <- pmax(0, -expm1(pmin(0, lp)))
      }
    } else if (is.finite(law$lower) && law$lower > 0) {
      d_L <- law$lower
      use <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-7 * min(d_L, 1 / rate) | d_lo < 1e-12 * d_L | x <= d_L)
      if (any(use)) {
        dl_u <- d_lo[use]
        ld_l <- .law_log_density(ctx, d_L)
        tiny <- dl_u < 1e-7 * min(d_L, 1 / rate)
        if (any(tiny)) {
          x_t <- pmin(law$upper, d_L + dl_u[tiny])
          ld_t <- .law_log_density(ctx, x_t)
          bad_t <- !is.finite(ld_l) | !is.finite(ld_t) | abs(ld_t - ld_l) > 1e-4
          if (any(bad_t)) tiny[which(tiny)[bad_t]] <- FALSE
        }
        tiny <- tiny | dl_u < 1e-12 * min(d_L, 1 / rate)
        p_sub <- numeric(length(dl_u))
        if (any(tiny)) {
          ld_mid <- rep(ld_l, sum(tiny))
          mid_x <- d_L + 0.5 * dl_u[tiny]
          mid_ok <- mid_x > d_L & mid_x < law$upper
          if (any(mid_ok)) {
            ld_m <- .law_log_density(ctx, mid_x[mid_ok])
            fin_m <- is.finite(ld_m) & abs(ld_m - ld_l) <= 1e-4
            if (any(fin_m)) ld_mid[which(mid_ok)[fin_m]] <- ld_m[fin_m]
          }
          p_sub[tiny] <- pmin(1, exp(ld_mid + log(dl_u[tiny])))
        }
        if (any(!tiny)) {
          p_base <- stats::pgamma(d_L, a, rate = rate)
          diff_p <- if (p_base > 0.5) {
            stats::pgamma(d_L, a, rate = rate, lower.tail = FALSE) -
              stats::pgamma(d_L + dl_u[!tiny], a, rate = rate, lower.tail = FALSE)
          } else {
            stats::pgamma(d_L + dl_u[!tiny], a, rate = rate) - p_base
          }
          p_sub[!tiny] <- pmin(1, pmax(0, diff_p * exp(-ctx$log_mass)))
        }
        left[use] <- p_sub
        right[use] <- pmax(0, 1 - p_sub)
      }
    }
  } else if (identical(law$distribution, "uniform")) {
    use_lo <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-6 * span_l | x <= law$lower)
    if (any(use_lo)) {
      left[use_lo] <- pmin(1, d_lo[use_lo] / span_l)
      right[use_lo] <- pmax(0, 1 - left[use_lo])
    }
    use_hi <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-6 * span_l | x >= law$upper)
    if (any(use_hi)) {
      right[use_hi] <- pmin(1, d_hi[use_hi] / span_l)
      left[use_hi] <- pmax(0, 1 - right[use_hi])
    }
  }
  # Smooth non-zero finite endpoints: only apply first-order endpoint tail when
  # endpoint + d loses double precision AND local log-density variation is flat.
  handled_lo <- identical(law$distribution, "beta") ||
    identical(law$distribution, "gamma") ||
    identical(law$distribution, "uniform") ||
    (is.finite(law$lower) && law$lower == 0)
  handled_hi <- identical(law$distribution, "beta") ||
    identical(law$distribution, "uniform") ||
    (is.finite(law$upper) && law$upper == 0)
  law_sc <- NULL
  get_law_sc <- function() {
    if (is.null(law_sc)) {
      q <- bt_quantile(law, c(0.1, 0.9))
      law_sc <<- max(.Machine$double.xmin, diff(q))
    }
    law_sc
  }
  if (!handled_lo && is.finite(law$lower)) {
    cand_lo <- is.finite(d_lo) & d_lo > 0 & (d_lo < 1e-8 * abs(law$lower) | x <= law$lower)
    if (any(cand_lo)) {
      ld_lo <- .law_log_density(ctx, law$lower)
      if (is.finite(ld_lo)) {
        use_lo <- cand_lo & d_lo < 1e-8 * get_law_sc()
        if (any(use_lo)) {
          # Verify local flatness whenever x_clamped is strictly interior.
          int_lo <- use_lo & x_clamped > law$lower & x_clamped < law$upper
          if (any(int_lo)) {
            ld_int <- .law_log_density(ctx, x_clamped[int_lo])
            bad_lo <- !is.finite(ld_int) | abs(ld_int - ld_lo) > 1e-4
            if (any(bad_lo)) use_lo[which(int_lo)[bad_lo]] <- FALSE
          }
          if (any(use_lo)) {
            ld_mid <- rep(ld_lo, sum(use_lo))
            mid_x <- law$lower + 0.5 * d_lo[use_lo]
            mid_ok <- mid_x > law$lower & mid_x < law$upper
            if (any(mid_ok)) {
              ld_m <- .law_log_density(ctx, mid_x[mid_ok])
              fin_m <- is.finite(ld_m) & abs(ld_m - ld_lo) <= 1e-4
              if (any(fin_m)) ld_mid[which(mid_ok)[fin_m]] <- ld_m[fin_m]
            }
            left[use_lo] <- pmin(1, exp(ld_mid + log(d_lo[use_lo])))
            right[use_lo] <- pmax(0, 1 - left[use_lo])
          }
        }
      }
    }
  }
  if (!handled_hi && is.finite(law$upper)) {
    cand_hi <- is.finite(d_hi) & d_hi > 0 & (d_hi < 1e-8 * abs(law$upper) | x >= law$upper)
    if (any(cand_hi)) {
      ld_hi <- .law_log_density(ctx, law$upper)
      if (is.finite(ld_hi)) {
        use_hi <- cand_hi & d_hi < 1e-8 * get_law_sc()
        if (any(use_hi)) {
          int_hi <- use_hi & x_clamped > law$lower & x_clamped < law$upper
          if (any(int_hi)) {
            ld_int <- .law_log_density(ctx, x_clamped[int_hi])
            bad_hi <- !is.finite(ld_int) | abs(ld_int - ld_hi) > 1e-4
            if (any(bad_hi)) use_hi[which(int_hi)[bad_hi]] <- FALSE
          }
          if (any(use_hi)) {
            ld_mid <- rep(ld_hi, sum(use_hi))
            mid_x <- law$upper - 0.5 * d_hi[use_hi]
            mid_ok <- mid_x > law$lower & mid_x < law$upper
            if (any(mid_ok)) {
              ld_m <- .law_log_density(ctx, mid_x[mid_ok])
              fin_m <- is.finite(ld_m) & abs(ld_m - ld_hi) <= 1e-4
              if (any(fin_m)) ld_mid[which(mid_ok)[fin_m]] <- ld_m[fin_m]
            }
            right[use_hi] <- pmin(1, exp(ld_mid + log(d_hi[use_hi])))
            left[use_hi] <- pmax(0, 1 - right[use_hi])
          }
        }
      }
    }
  }
  list(below = if (scale > 0) left else right, above = if (scale > 0) right else left)
}

# Order-independent compressed Shewchuk expansion sum of IEEE-754 doubles
# (Grow-Expansion + Compress), guaranteeing identical rounding across term
# orders, architectures, and model-coordinate vs literal-offset partitions.
.exact_sum_terms <- function(vals) {
  vals <- unname(vals[vals != 0])
  n <- length(vals)
  if (n == 0L) return(0)
  if (n == 1L) return(vals[1L])
  if (n == 2L) return(vals[1L] + vals[2L])
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  for (v in vals) e <- grow(e, v)
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  e[length(e)]
}

# Canonical forward projection sum of coordinate products wi * xi and literal
# offset products off_w * off_x in one exact-expansion sum so prior partitions,
# separated atoms, point-null detection, and bt_project() agree identically.
.exact_dot_matrix <- function(M, w, offset = 0) {
  n <- nrow(M)
  k <- length(w)
  off <- .parse_offset(offset)
  off_p <- if (length(off$w)) off$w * off$x else numeric(0)
  if (n == 0L) return(numeric(0))
  if (k == 0L) return(rep(.exact_sum_terms(off_p), n))
  wu <- unname(w)
  nz <- wu != 0
  wu <- wu[nz]
  M <- M[, nz, drop = FALSE]
  if (!length(wu)) return(rep(.exact_sum_terms(off_p), n))
  if (length(wu) + length(off_p) <= 2L) {
    if (length(wu) == 1L && length(off_p) == 0L) return(wu[1L] * M[, 1L])
    if (length(wu) == 1L && length(off_p) == 1L) return(wu[1L] * M[, 1L] + off_p[1L])
    return(wu[1L] * M[, 1L] + wu[2L] * M[, 2L])
  }
  if (n > 8L) {
    keys <- do.call(paste, c(lapply(seq_len(ncol(M)), function(j) sprintf("%a", M[, j])), sep = "|"))
    uk <- unique(keys)
    if (length(uk) < n) {
      first_idx <- match(uk, keys)
      uvals <- vapply(first_idx, function(r) .exact_sum_terms(c(wu * M[r, ], off_p)), numeric(1))
      return(uvals[match(keys, uk)])
    }
  }
  vapply(seq_len(n), function(r) .exact_sum_terms(c(wu * M[r, ], off_p)), numeric(1))
}

.exact_dot_vec <- function(w, x, offset = 0) {
  off <- .parse_offset(offset)
  off_p <- if (length(off$w)) off$w * off$x else numeric(0)
  p <- if (length(w)) unname(w) * unname(x) else numeric(0)
  .exact_sum_terms(c(p, off_p))
}

# Exact floating-point expansion sum of products sum(ws * xs) using
# Veltkamp-Dekker TwoProd and Shewchuk Grow-Expansion + Compress. Returns
# the compressed non-overlapping expansion (leading double last).
.exact_sum_prods_exp <- function(ws, xs) {
  split_c <- 134217729
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  for (i in seq_along(ws)) {
    wi <- unname(ws[i])
    xi <- unname(xs[i])
    if (wi == 0 || xi == 0) next
    p <- wi * xi
    cw <- split_c * wi
    wh <- cw - (cw - wi)
    wl <- wi - wh
    cx <- split_c * xi
    xh <- cx - (cx - xi)
    xl <- xi - xh
    ep <- ((wh * xh - p) + wh * xl + wl * xh) + wl * xl
    if (!is.finite(ep)) ep <- 0
    e <- grow(e, ep)
    e <- grow(e, p)
  }
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  nz <- e != 0
  if (!any(nz)) return(0)
  e[nz]
}

.exact_sum_prods <- function(ws, xs) {
  e <- .exact_sum_prods_exp(ws, xs)
  e[length(e)]
}

.exact_sum_prods_dd <- function(ws, xs) {
  e <- .exact_sum_prods_exp(ws, xs)
  k <- length(e)
  c(e[k], if (k > 1L) e[k - 1L] else 0)
}

.conv_end_asymp <- function(law, ctx, side) {
  end <- if (identical(side, "lower")) law$lower else law$upper
  if (!is.finite(end)) return(list(order = Inf, log_c = -Inf))
  if (identical(law$distribution, "beta")) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    if (identical(side, "lower") && end == 0) {
      return(list(order = a, log_c = -lbeta(a, b) - ctx$log_mass))
    }
    if (identical(side, "upper") && end == 1) {
      return(list(order = b, log_c = -lbeta(a, b) - ctx$log_mass))
    }
  }
  if (identical(law$distribution, "gamma") && identical(side, "lower") && end == 0) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    return(list(order = a, log_c = a * log(rate) - lgamma(a) - ctx$log_mass))
  }
  ld <- .law_log_density(ctx, end)
  if (is.finite(ld)) return(list(order = 1, log_c = ld))
  list(order = Inf, log_c = -Inf)
}

# Integrate the two-coordinate convolution S = w[1]*X1 + w[2]*X2 + sum(fixed_w*fixed_x)
# directly on the z-coordinate of one factor, anchoring panels at BOTH laws' quantiles,
# support edges, and singular endpoints while determining exact signed endpoint residuals
# directly against the unrounded threshold and fixed coordinates.
.convolve_pair <- function(laws, w, at, need = "all", fixed_w = numeric(0), fixed_x = numeric(0),
                           w_err = NULL) {
  span <- vapply(laws, function(law) diff(bt_quantile(law, c(0.1, 0.9))), 0)
  sing <- vapply(laws, function(law) {
    min(.conv_end_order(law, "lower"), .conv_end_order(law, "upper")) < 1
  }, logical(1))
  if (sing[1L] && !sing[2L]) {
    large <- 1L; small <- 2L
  } else if (sing[2L] && !sing[1L]) {
    large <- 2L; small <- 1L
  } else {
    large <- which.max(abs(w) * span)
    small <- 3L - large
  }
  selected <- laws[[large]]
  mixture <- laws[[small]]
  w_l <- unname(w[large])
  w_s <- unname(w[small])
  we_l <- if (is.null(w_err)) numeric(0) else unname(w_err[[large]])
  we_s <- if (is.null(w_err)) numeric(0) else unname(w_err[[small]])
  ctx_mix <- .law_context(mixture)
  ctx_sel <- .law_context(selected)

  offset <- .exact_dot_vec(fixed_w, fixed_x)
  at_adj <- at - offset
  ratio_w <- abs(w_s / w_l)
  same_sign <- w_s * w_l > 0
  sel_side_a <- if (same_sign) "upper" else "lower"
  sel_side_b <- if (same_sign) "lower" else "upper"
  sel_end_a <- if (same_sign) selected$upper else selected$lower
  sel_end_b <- if (same_sign) selected$lower else selected$upper

  corner_res <- function(y_val, z_val) {
    ws_c <- c(we_l, w_l, we_s, w_s, unname(fixed_w), -1)
    xs_c <- c(rep(y_val, length(we_l) + 1L), rep(z_val, length(we_s) + 1L), unname(fixed_x), at)
    .exact_sum_prods(ws_c, xs_c)
  }

  touch_density <- function(mix_side, sel_side) {
    if (identical(need, "probability")) return(0)
    a1 <- .conv_end_asymp(mixture, ctx_mix, mix_side)
    a2 <- .conv_end_asymp(selected, ctx_sel, sel_side)
    if (!is.finite(a1$log_c) || !is.finite(a2$log_c)) return(0)
    ord_diff <- .exact_sum_prods(c(1, 1, -1), c(a1$order, a2$order, 1))
    if (ord_diff < 0) return(Inf)
    if (ord_diff == 0) {
      return(exp(a1$log_c + a2$log_c + lbeta(a1$order, a2$order) -
                   a1$order * log(abs(w_s)) - a2$order * log(abs(w_l))))
    }
    0
  }

  z_lo <- mixture$lower
  z_hi <- mixture$upper
  z_sel_raw <- (at_adj - w_l * c(selected$lower, selected$upper)) / w_s
  if (any(is.nan(z_sel_raw))) .ordinate_error("Invalid integration boundary.")
  z_sel_ends <- sort(z_sel_raw)

  # Exact disjointness and outer touching-boundary checks using unrounded corner residuals.
  diff_hi_a <- Inf
  if (is.finite(z_hi) && is.finite(sel_end_a)) {
    diff_hi_a <- corner_res(sel_end_a, z_hi) / w_s
    if (diff_hi_a <= 0) {
      bel <- as.numeric(w_s > 0)
      dens_touch <- if (diff_hi_a == 0) touch_density("upper", sel_side_a) else 0
      return(c(density = dens_touch, below = bel, above = 1 - bel, atom = 0))
    }
  }
  diff_b_lo <- Inf
  if (is.finite(z_lo) && is.finite(sel_end_b)) {
    diff_b_lo <- -corner_res(sel_end_b, z_lo) / w_s
    if (diff_b_lo <= 0) {
      bel <- as.numeric(w_s < 0)
      dens_touch <- if (diff_b_lo == 0) touch_density("lower", sel_side_b) else 0
      return(c(density = dens_touch, below = bel, above = 1 - bel, atom = 0))
    }
  }

  z_a <- max(z_lo, z_sel_ends[1L])
  z_b <- min(z_hi, z_sel_ends[2L])

  # Determine which coordinate clips each integration endpoint from exact signed residuals.
  if (!is.finite(z_a)) {
    gap_z_mix_a <- Inf; gap_z_sel_a <- Inf; gap_sel_a <- Inf
  } else if (is.finite(z_lo) && is.finite(sel_end_a)) {
    delta_a <- corner_res(sel_end_a, z_lo) / w_s
    if (delta_a > 0) {
      z_a <- z_lo
      gap_z_mix_a <- 0
      gap_z_sel_a <- delta_a
      gap_sel_a <- ratio_w * delta_a
    } else if (delta_a < 0) {
      gap_sel_a <- 0
      gap_z_sel_a <- 0
      gap_z_mix_a <- -delta_a
    } else {
      z_a <- z_lo
      gap_sel_a <- 0
      gap_z_sel_a <- 0
      gap_z_mix_a <- 0
    }
  } else if (is.finite(z_lo)) {
    z_a <- z_lo
    gap_z_mix_a <- 0; gap_z_sel_a <- Inf; gap_sel_a <- Inf
  } else {
    gap_z_mix_a <- Inf; gap_z_sel_a <- 0; gap_sel_a <- 0
  }

  if (!is.finite(z_b)) {
    gap_z_mix_b <- Inf; gap_z_sel_b <- Inf; gap_sel_b <- Inf
  } else if (is.finite(z_hi) && is.finite(sel_end_b)) {
    delta_b <- -corner_res(sel_end_b, z_hi) / w_s
    if (delta_b > 0) {
      z_b <- z_hi
      gap_z_mix_b <- 0
      gap_z_sel_b <- delta_b
      gap_sel_b <- ratio_w * delta_b
    } else if (delta_b < 0) {
      gap_sel_b <- 0
      gap_z_sel_b <- 0
      gap_z_mix_b <- -delta_b
    } else {
      z_b <- z_hi
      gap_sel_b <- 0
      gap_z_sel_b <- 0
      gap_z_mix_b <- 0
    }
  } else if (is.finite(z_hi)) {
    z_b <- z_hi
    gap_z_mix_b <- 0; gap_z_sel_b <- Inf; gap_sel_b <- Inf
  } else {
    gap_z_mix_b <- Inf; gap_z_sel_b <- 0; gap_sel_b <- 0
  }

  mix_sc <- abs(span[small])
  sel_sc <- abs(w_l * span[large] / w_s)

  # Classify exact coincident-singularity divergence unconditionally before
  # selecting the quadrature parameterization so probability integration is
  # preserved even on narrow intersections.
  ord_mix_lo_ex <- if (is.finite(z_a) && gap_z_mix_a == 0) .conv_end_order(mixture, "lower") else 1
  ord_mix_hi_ex <- if (is.finite(z_b) && gap_z_mix_b == 0) .conv_end_order(mixture, "upper") else 1
  ord_sel_a_ex <- if (is.finite(z_a) && gap_sel_a == 0) .conv_end_order(selected, sel_side_a) else 1
  ord_sel_b_ex <- if (is.finite(z_b) && gap_sel_b == 0) .conv_end_order(selected, sel_side_b) else 1
  dens_inf <- !identical(need, "probability") && (
    (is.finite(z_a) && gap_z_mix_a == 0 && gap_sel_a == 0 &&
       .exact_sum_prods(c(1, 1, -1), c(ord_mix_lo_ex, ord_sel_a_ex, 1)) <= 0) ||
    (is.finite(z_b) && gap_z_mix_b == 0 && gap_sel_b == 0 &&
       .exact_sum_prods(c(1, 1, -1), c(ord_mix_hi_ex, ord_sel_b_ex, 1)) <= 0)
  )
  need_dens <- !identical(need, "probability") && !dens_inf
  if (identical(need, "density") && dens_inf) {
    return(c(density = Inf, below = 0, above = 0, atom = 0))
  }

  is_outer_hi <- gap_sel_a == 0 && gap_z_mix_b == 0 && is.finite(diff_hi_a) && diff_hi_a > 0
  is_outer_lo <- gap_z_mix_a == 0 && gap_sel_b == 0 && is.finite(diff_b_lo) && diff_b_lo > 0
  sp_exact <- if (is_outer_hi) diff_hi_a else if (is_outer_lo) diff_b_lo else Inf
  outer_ref_sc <- max(.Machine$double.xmin,
                      abs(if (is_outer_hi) z_hi else if (is_outer_lo) z_lo else 0),
                      mix_sc, sel_sc)
  narrow_outer <- (is_outer_hi || is_outer_lo) && is.finite(sp_exact) && sp_exact > 0 &&
    sp_exact < 1e-6 * outer_ref_sc

  if (!narrow_outer && z_a >= z_b) {
    .ordinate_error("The prior convolution could not be resolved.")
  }

  if (narrow_outer) {
    if (is_outer_hi) {
      p_hi_out <- 0
      active_mass <- .conv_law_tails(mixture, ctx_mix, z_hi - sp_exact, 1,
                                     if (is.finite(z_lo)) max(0, (z_hi - z_lo) - sp_exact) else Inf,
                                     sp_exact)$above
      p_lo_out <- max(0, 1 - active_mass)
    } else {
      p_lo_out <- 0
      active_mass <- .conv_law_tails(mixture, ctx_mix, z_lo + sp_exact, 1,
                                     sp_exact,
                                     if (is.finite(z_hi)) max(0, (z_hi - z_lo) - sp_exact) else Inf)$below
      p_hi_out <- max(0, 1 - active_mass)
    }
    base_bel <- if (w_s > 0) p_lo_out else p_hi_out
    base_abv <- if (w_s > 0) p_hi_out else p_lo_out
    ord_lo <- if (is_outer_hi) .conv_end_order(selected, sel_side_a) else .conv_end_order(mixture, "lower")
    ord_hi <- if (is_outer_hi) .conv_end_order(mixture, "upper") else .conv_end_order(selected, sel_side_b)
    q_l <- if (ord_lo < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_lo))))
    } else if (is.finite(ord_lo) && ord_lo != floor(ord_lo)) 2 else 1
    q_r <- if (ord_hi < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_hi))))
    } else if (is.finite(ord_hi) && ord_hi != floor(ord_hi)) 2 else 1
    has_left_inf <- FALSE
    has_right_inf <- FALSE
    nb <- 0L
    raw_br <- numeric(0)
    u_br_l <- c(0, 1)
    u_br_r <- c(0, 1)
    tail_sc <- max(.Machine$double.xmin, mix_sc, sel_sc)
    cap_lo <- if (is_outer_hi) z_hi - sp_exact else z_lo
    cap_hi <- if (is_outer_hi) z_hi else z_lo + sp_exact
  } else {
    p_lo_out <- if (is.finite(z_a) && gap_z_mix_a > 0) {
      if (is.finite(z_lo)) {
        .conv_law_tails(mixture, ctx_mix, z_a, 1, gap_z_mix_a,
                        if (is.finite(z_hi)) max(0, z_hi - z_a) else Inf)$below
      } else {
        bt_law_probability(mixture, z_a)$below
      }
    } else 0
    p_hi_out <- if (is.finite(z_b) && gap_z_mix_b > 0) {
      if (is.finite(z_hi)) {
        .conv_law_tails(mixture, ctx_mix, z_b, 1,
                        if (is.finite(z_lo)) max(0, z_b - z_lo) else Inf,
                        gap_z_mix_b)$above
      } else {
        bt_law_probability(mixture, z_b)$above
      }
    } else 0
    base_bel <- if (w_s > 0) p_lo_out else p_hi_out
    base_abv <- if (w_s > 0) p_hi_out else p_lo_out
    active_mass <- if (gap_z_mix_a == 0 && gap_z_mix_b == 0) {
      1
    } else if (p_lo_out + p_hi_out <= 0.5) {
      max(0, 1 - p_lo_out - p_hi_out)
    } else if (gap_z_mix_a == 0) {
      if (is.finite(z_hi)) {
        .conv_law_tails(mixture, ctx_mix, z_b, 1,
                        if (is.finite(z_lo)) max(0, z_b - z_lo) else Inf,
                        gap_z_mix_b)$below
      } else {
        bt_law_probability(mixture, z_b)$below
      }
    } else if (gap_z_mix_b == 0) {
      if (is.finite(z_lo)) {
        .conv_law_tails(mixture, ctx_mix, z_a, 1, gap_z_mix_a,
                        if (is.finite(z_hi)) max(0, z_hi - z_a) else Inf)$above
      } else {
        bt_law_probability(mixture, z_a)$above
      }
    } else {
      pl <- bt_law_probability(mixture, z_a)
      ph <- bt_law_probability(mixture, z_b)
      if (pl$above < ph$below) max(0, pl$above - ph$above) else max(0, ph$below - pl$below)
    }

    q_grid <- c(1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99,
                1 - 1e-4, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
    z_mix_q <- bt_quantile(mixture, q_grid)
    z_sel_q <- (at_adj - w_l * bt_quantile(selected, q_grid)) / w_s
    z_med_mix <- bt_quantile(mixture, 0.5)
    z_med_sel <- (at_adj - w_l * bt_quantile(selected, 0.5)) / w_s
    z_raw <- c(z_mix_q, z_sel_q, 0.5 * (z_med_mix + z_med_sel))
    z_in <- z_raw[is.finite(z_raw) & z_raw > z_a & z_raw < z_b]

    tail_sc <- max(.Machine$double.xmin, mix_sc, sel_sc)
    cap_lo <- if (is.finite(z_a)) z_a else if (length(z_in)) min(z_in) else min(0, if (is.finite(z_b)) z_b - tail_sc else -tail_sc)
    cap_hi <- if (is.finite(z_b)) z_b else if (length(z_in)) max(z_in) else max(0, if (is.finite(z_a)) z_a + tail_sc else tail_sc)
    if (cap_hi <= cap_lo) {
      if (!is.finite(z_a)) cap_lo <- cap_hi - tail_sc
      if (!is.finite(z_b)) cap_hi <- cap_lo + tail_sc
    }

    span_fin <- cap_hi - cap_lo

    # Activate power warps for both exact and near-boundary singularities (no endpoint snapping).
    near_lim <- 0.05 * span_fin
    ord_mix_lo <- if (is.finite(z_a) && gap_z_mix_a < near_lim) .conv_end_order(mixture, "lower") else 1
    ord_mix_hi <- if (is.finite(z_b) && gap_z_mix_b < near_lim) .conv_end_order(mixture, "upper") else 1
    ord_sel_a <- if (is.finite(z_a) && gap_z_sel_a < near_lim) .conv_end_order(selected, sel_side_a) else 1
    ord_sel_b <- if (is.finite(z_b) && gap_z_sel_b < near_lim) .conv_end_order(selected, sel_side_b) else 1
    ord_lo <- if (need_dens) min(ord_mix_lo + ord_sel_a - 1, ord_mix_lo, ord_sel_a) else min(ord_mix_lo, ord_sel_a)
    ord_hi <- if (need_dens) min(ord_mix_hi + ord_sel_b - 1, ord_mix_hi, ord_sel_b) else min(ord_mix_hi, ord_sel_b)
    q_l <- if (ord_lo < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_lo))))
    } else if (is.finite(ord_lo) && ord_lo != floor(ord_lo)) 2 else 1
    q_r <- if (ord_hi < 1) {
      min(64, max(2, ceiling(2 / max(0.05, ord_hi))))
    } else if (is.finite(ord_hi) && ord_hi != floor(ord_hi)) 2 else 1

    tol_b <- 1e-12 * span_fin
    min_sc <- min(max(.Machine$double.xmin, mix_sc), max(.Machine$double.xmin, sel_sc))
    guard_sc <- min(0.15 * span_fin, 0.1 * min_sc)
    lo_g <- if (q_l > 1) cap_lo + guard_sc else cap_lo + tol_b
    hi_g <- if (q_r > 1) cap_hi - guard_sc else cap_hi - tol_b
    z_mid <- sort(unique(z_in[z_in > lo_g & z_in < hi_g]))
    raw_br <- c(cap_lo, z_mid, cap_hi)
    if (length(raw_br) > 2L) {
      keep_br <- rep(TRUE, length(raw_br))
      last_k <- raw_br[1L]
      for (idx in 2L:(length(raw_br) - 1L)) {
        ref_i <- max(abs(raw_br[idx]), span_fin)
        step_tol <- max(1e-14 * ref_i, min(1e-12 * ref_i, 0.05 * min_sc))
        if (raw_br[idx] - last_k <= step_tol) {
          keep_br[idx] <- FALSE
        } else {
          last_k <- raw_br[idx]
        }
      }
      raw_br <- raw_br[keep_br]
    }
    if (length(raw_br) == 2L && is.finite(z_a) && is.finite(z_b)) {
      raw_br <- c(cap_lo, 0.5 * (cap_lo + cap_hi), cap_hi)
    }
    nb <- length(raw_br) - 1L
    has_left_inf <- !is.finite(z_a)
    has_right_inf <- !is.finite(z_b)
  }

  eval_points <- function(z_pts, d_a, d_b) {
    n_z <- length(z_pts)
    dens <- bel <- abv <- mix_d <- numeric(n_z)
    ok <- is.finite(z_pts) & d_a > 0 & d_b > 0
    if (!any(ok)) return(list(density = dens, below = bel, above = abv, mix = mix_d))
    idx <- which(ok)
    zv <- z_pts[idx]
    da <- d_a[idx]
    db <- d_b[idx]
    mix_d_lo <- if (is.finite(z_lo)) gap_z_mix_a + da else rep(Inf, length(idx))
    mix_d_hi <- if (is.finite(z_hi)) gap_z_mix_b + db else rep(Inf, length(idx))
    lm <- .conv_log_density(mixture, ctx_mix, zv, mix_d_lo, mix_d_hi)
    fin_m <- is.finite(lm)
    if (!any(fin_m)) return(list(density = dens, below = bel, above = abv, mix = mix_d))
    idx <- idx[fin_m]; zv <- zv[fin_m]; da <- da[fin_m]; db <- db[fin_m]; lm <- lm[fin_m]
    mix_d[idx] <- exp(lm)
    if (same_sign) {
      sel_d_hi <- if (is.finite(selected$upper)) gap_sel_a + ratio_w * da else rep(Inf, length(idx))
      sel_d_lo <- if (is.finite(selected$lower)) gap_sel_b + ratio_w * db else rep(Inf, length(idx))
    } else {
      sel_d_lo <- if (is.finite(selected$lower)) gap_sel_a + ratio_w * da else rep(Inf, length(idx))
      sel_d_hi <- if (is.finite(selected$upper)) gap_sel_b + ratio_w * db else rep(Inf, length(idx))
    }
    y_sel <- if (narrow_outer) {
      if (is_outer_hi) {
        if (same_sign) selected$upper - ratio_w * da else selected$lower + ratio_w * da
      } else {
        if (same_sign) selected$lower + ratio_w * db else selected$upper - ratio_w * db
      }
    } else {
      (at_adj - w_s * zv) / w_l
    }
    if (need_dens) {
      ls <- .conv_log_density(selected, ctx_sel, y_sel, sel_d_lo, sel_d_hi) - log(abs(w_l))
      ld <- lm + ls
      ok_d <- is.finite(ld)
      if (any(ok_d)) dens[idx[ok_d]] <- exp(ld[ok_d])
    }
    if (!identical(need, "density")) {
      ps <- .conv_law_tails(selected, ctx_sel, y_sel, w_l, sel_d_lo, sel_d_hi)
      lb <- lm + ifelse(ps$below > 0, log(ps$below), -Inf)
      la <- lm + ifelse(ps$above > 0, log(ps$above), -Inf)
      ok_b <- is.finite(lb); ok_a <- is.finite(la)
      if (any(ok_b)) bel[idx[ok_b]] <- exp(lb[ok_b])
      if (any(ok_a)) abv[idx[ok_a]] <- exp(la[ok_a])
    }
    list(density = dens, below = bel, above = abv, mix = mix_d)
  }

  # Split warped u-panels at geometric crossover knees d = gap * 100^k so
  # near-endpoint singularities remain analytic on every sub-panel without moving the boundary.
  u_subbreaks <- function(gaps, sp_k, q_p) {
    pts <- c(0, 1)
    for (gz in gaps) {
      if (is.finite(gz) && gz > 0 && gz < sp_k) {
        d_cur <- gz
        while (d_cur < 0.5 * sp_k) {
          uk <- (d_cur / sp_k)^(1 / q_p)
          if (uk > 1e-14 && uk < 0.98) pts <- c(pts, uk)
          d_cur <- d_cur * 100
        }
      }
    }
    pts <- sort(unique(pts))
    keep <- c(TRUE, diff(pts) > 1e-9)
    pts <- pts[keep]
    if (pts[length(pts)] < 1) pts <- c(pts, 1)
    pts
  }

  if (!narrow_outer) {
    u_br_l <- if (is.finite(z_a) && q_l > 1 && nb >= 1L) {
      u_subbreaks(c(gap_z_sel_a, gap_z_mix_a), raw_br[2L] - raw_br[1L], q_l)
    } else c(0, 1)
    u_br_r <- if (is.finite(z_b) && q_r > 1 && nb >= 1L) {
      u_subbreaks(c(gap_z_sel_b, gap_z_mix_b), raw_br[nb + 1L] - raw_br[nb], q_r)
    } else c(0, 1)
  }

  eval_gl <- function(n_half) {
    gl <- .conv_gl_rule(n_half)
    if (narrow_outer) {
      u <- gl$x
      da_1 <- 0.5 * sp_exact * u^q_l
      db_1 <- sp_exact - da_1
      z_1 <- if (is_outer_hi) z_hi - db_1 else z_lo + da_1
      w_1 <- 0.5 * sp_exact * q_l * u^(q_l - 1) * gl$w
      db_2 <- 0.5 * sp_exact * u^q_r
      da_2 <- sp_exact - db_2
      z_2 <- if (is_outer_hi) z_hi - db_2 else z_lo + da_2
      w_2 <- 0.5 * sp_exact * q_r * u^(q_r - 1) * gl$w
      vals <- eval_points(c(z_1, z_2), c(da_1, da_2), c(db_1, db_2))
      w_all <- c(w_1, w_2)
      add_d <- sum(vals$density * w_all)
      add_bel <- sum(vals$below * w_all)
      add_abv <- sum(vals$above * w_all)
      mix_mass <- sum(vals$mix * w_all)
      return(c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
               add_sum = add_bel + add_abv, mix_mass = mix_mass))
    }
    n_tot <- nb + as.integer(has_left_inf) + as.integer(has_right_inf) +
      (length(u_br_l) - 2L) + (length(u_br_r) - 2L)
    z_list <- da_list <- db_list <- w_list <- vector("list", n_tot)
    pos <- 0L
    if (has_left_inf) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      z_list[[pos]] <- cap_lo - sh
      da_list[[pos]] <- rep(Inf, length(u))
      db_list[[pos]] <- if (is.finite(z_b)) (z_b - cap_lo) + sh else rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    for (k in seq_len(nb)) {
      a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
      if (sp_k <= 0) next
      if (k == 1L && is.finite(z_a) && q_l > 1) {
        for (j in seq_len(length(u_br_l) - 1L)) {
          u0 <- u_br_l[j]; u1 <- u_br_l[j + 1L]; du <- u1 - u0
          u <- u0 + du * gl$x
          pos <- pos + 1L
          da_k <- sp_k * u^q_l
          z_list[[pos]] <- a_p + da_k
          da_list[[pos]] <- da_k
          db_list[[pos]] <- if (is.finite(z_b)) (z_b - a_p) - da_k else rep(Inf, length(da_k))
          w_list[[pos]] <- sp_k * q_l * u^(q_l - 1) * du * gl$w
        }
      } else if (k == nb && is.finite(z_b) && q_r > 1) {
        for (j in seq_len(length(u_br_r) - 1L)) {
          u0 <- u_br_r[j]; u1 <- u_br_r[j + 1L]; du <- u1 - u0
          u <- u0 + du * gl$x
          pos <- pos + 1L
          db_k <- sp_k * u^q_r
          z_list[[pos]] <- b_p - db_k
          da_list[[pos]] <- if (is.finite(z_a)) (b_p - z_a) - db_k else rep(Inf, length(db_k))
          db_list[[pos]] <- db_k
          w_list[[pos]] <- sp_k * q_r * u^(q_r - 1) * du * gl$w
        }
      } else {
        pos <- pos + 1L
        u <- gl$x
        z_list[[pos]] <- a_p + sp_k * u
        da_list[[pos]] <- if (is.finite(z_a)) (a_p - z_a) + sp_k * u else rep(Inf, length(u))
        db_list[[pos]] <- if (is.finite(z_b)) (z_b - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
        w_list[[pos]] <- sp_k * gl$w
      }
    }
    if (has_right_inf) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      z_list[[pos]] <- cap_hi + sh
      da_list[[pos]] <- if (is.finite(z_a)) (cap_hi - z_a) + sh else rep(Inf, length(u))
      db_list[[pos]] <- rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    z_all <- unlist(z_list[seq_len(pos)], use.names = FALSE)
    da_all <- unlist(da_list[seq_len(pos)], use.names = FALSE)
    db_all <- unlist(db_list[seq_len(pos)], use.names = FALSE)
    w_all <- unlist(w_list[seq_len(pos)], use.names = FALSE)
    vals <- eval_points(z_all, da_all, db_all)
    add_d <- sum(vals$density * w_all)
    add_bel <- sum(vals$below * w_all)
    add_abv <- sum(vals$above * w_all)
    mix_mass <- sum(vals$mix * w_all)
    c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
      add_sum = add_bel + add_abv, mix_mass = mix_mass)
  }

  eval_adaptive <- function() {
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_field <- function(field) {
      tot_split <- 0
      tot_err <- 0
      add_p <- function(res) {
        tot_split <<- tot_split + res[["split"]]
        tot_err <<- tot_err + abs(res[["whole"]] - res[["split"]])
      }
      if (narrow_outer) {
        add_p(eval_panel(function(u) {
          da_u <- 0.5 * sp_exact * u^q_l
          db_u <- sp_exact - da_u
          zv <- if (is_outer_hi) z_hi - db_u else z_lo + da_u
          eval_points(zv, da_u, db_u)[[field]] * 0.5 * sp_exact * q_l * u^(q_l - 1)
        }, 0, 1))
        add_p(eval_panel(function(u) {
          db_u <- 0.5 * sp_exact * u^q_r
          da_u <- sp_exact - db_u
          zv <- if (is_outer_hi) z_hi - db_u else z_lo + da_u
          eval_points(zv, da_u, db_u)[[field]] * 0.5 * sp_exact * q_r * u^(q_r - 1)
        }, 0, 1))
      }
      if (has_left_inf) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          da_u <- rep(Inf, length(u))
          db_u <- if (is.finite(z_b)) (z_b - cap_lo) + sh else rep(Inf, length(u))
          eval_points(cap_lo - sh, da_u, db_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      for (k in seq_len(nb)) {
        a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
        if (sp_k <= 0) next
        if (k == 1L && is.finite(z_a) && q_l > 1) {
          fn_l <- function(u) {
            da_u <- sp_k * u^q_l
            db_u <- if (is.finite(z_b)) (z_b - a_p) - da_u else rep(Inf, length(u))
            eval_points(a_p + da_u, da_u, db_u)[[field]] * sp_k * q_l * u^(q_l - 1)
          }
          for (j in seq_len(length(u_br_l) - 1L)) add_p(eval_panel(fn_l, u_br_l[j], u_br_l[j + 1L]))
        } else if (k == nb && is.finite(z_b) && q_r > 1) {
          fn_r <- function(u) {
            db_u <- sp_k * u^q_r
            da_u <- if (is.finite(z_a)) (b_p - z_a) - db_u else rep(Inf, length(u))
            eval_points(b_p - db_u, da_u, db_u)[[field]] * sp_k * q_r * u^(q_r - 1)
          }
          for (j in seq_len(length(u_br_r) - 1L)) add_p(eval_panel(fn_r, u_br_r[j], u_br_r[j + 1L]))
        } else {
          add_p(eval_panel(function(u) {
            da_u <- if (is.finite(z_a)) (a_p - z_a) + sp_k * u else rep(Inf, length(u))
            db_u <- if (is.finite(z_b)) (z_b - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
            eval_points(a_p + sp_k * u, da_u, db_u)[[field]] * sp_k
          }, 0, 1))
        }
      }
      if (has_right_inf) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          da_u <- if (is.finite(z_a)) (cap_hi - z_a) + sh else rep(Inf, length(u))
          db_u <- rep(Inf, length(u))
          eval_points(cap_hi + sh, da_u, db_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      d_val <- if (!need_dens) 0 else integrate_field("density")
      bel_add <- if (identical(need, "density")) 0 else integrate_field("below")
      abv_add <- if (identical(need, "density")) 0 else integrate_field("above")
      mix_m <- if (identical(need, "density") && active_mass > 1e-280) integrate_field("mix") else bel_add + abv_add
      c(density = d_val, below = base_bel + bel_add, above = base_abv + abv_add,
        add_sum = bel_add + abv_add, mix_mass = mix_m)
    }, error = function(e) c(density = NA_real_, below = NA_real_, above = NA_real_,
                             add_sum = NA_real_, mix_mass = NA_real_))
  }

  conv_ok <- function(old, new, tol) {
    if (active_mass > 1e-280 &&
        (!is.finite(new[["mix_mass"]]) || abs(new[["mix_mass"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
      return(FALSE)
    }
    if (need_dens) {
      d_new <- new[["density"]]; d_old <- old[["density"]]
      if (!is.finite(d_new) || abs(d_new - d_old) > tol * max(1e-290, abs(d_new))) return(FALSE)
    }
    if (!identical(need, "density")) {
      p_new <- c(new[["below"]], new[["above"]])
      p_old <- c(old[["below"]], old[["above"]])
      if (any(!is.finite(p_new))) return(FALSE)
      tot <- sum(p_new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      if (active_mass > 1e-280 &&
          (!is.finite(new[["add_sum"]]) || abs(new[["add_sum"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
        return(FALSE)
      }
      if (any(abs(p_new - p_old) > tol * pmax(1e-290, abs(p_new)))) return(FALSE)
    }
    TRUE
  }

  c_c <- eval_gl(48L); c_f <- eval_gl(96L)
  settled <- conv_ok(c_c, c_f, 1e-6)
  if (!settled) {
    c_c <- c_f; c_f <- eval_gl(192L)
    settled <- conv_ok(c_c, c_f, 1e-5)
  }
  if (!settled) {
    c_ad <- eval_adaptive()
    mass_ok <- active_mass <= 1e-280 || (is.finite(c_ad[["mix_mass"]]) &&
      abs(c_ad[["mix_mass"]] - active_mass) <= 1e-4 * active_mass)
    dens_ok <- !need_dens || (is.finite(c_ad[["density"]]) && mass_ok)
    prob_ok <- identical(need, "density") ||
      (is.finite(c_ad[["below"]]) && is.finite(c_ad[["above"]]) &&
       abs(c_ad[["below"]] + c_ad[["above"]] - 1) <= 1e-4 &&
       (active_mass <= 1e-280 || (is.finite(c_ad[["add_sum"]]) &&
         abs(c_ad[["add_sum"]] - active_mass) <= 1e-4 * active_mass)))
    if (dens_ok && prob_ok) {
      c_f <- c_ad
      settled <- TRUE
    }
  }
  if (!settled) .ordinate_error("The prior convolution could not be resolved.")
  d_out <- if (dens_inf) Inf else unname(c_f[["density"]])
  if (identical(need, "density")) {
    return(c(density = d_out, below = 0, above = 0, atom = 0))
  }
  tot_f <- unname(c_f[["below"]] + c_f[["above"]])
  c(density = d_out, below = unname(c_f[["below"]]) / tot_f,
    above = unname(c_f[["above"]]) / tot_f, atom = 0)
}

.reduce_linear_component <- function(laws, w, on, chart, w_err = NULL) {
  if (any(vapply(laws, inherits, logical(1), "structured_law"))) {
    .model_stop("The null shrinkage law needs a joint prior calculation.",
                "BayesTools_linear_target_unavailable")
  }
  fixed <- vapply(laws, function(law) law$distribution == "point", logical(1))
  fixed_w <- w[fixed]
  fixed_x <- vapply(laws[fixed], function(law) law$parameters$location, numeric(1))
  has_fixed_err <- FALSE
  if (!is.null(w_err)) {
    fe_list <- w_err[fixed]
    if (any(lengths(fe_list) > 0L)) {
      has_fixed_err <- TRUE
      fixed_w <- c(unname(fixed_w), unlist(fe_list, use.names = FALSE))
      fixed_x <- c(unname(fixed_x), rep(unname(fixed_x), lengths(fe_list)))
    }
  }
  offset <- .exact_dot_vec(fixed_w, fixed_x)
  if (all(fixed)) {
    return(list(point = TRUE, offset = offset, fixed_w = fixed_w, fixed_x = fixed_x,
                has_w_err = has_fixed_err))
  }
  laws <- laws[!fixed]
  active <- w[!fixed]
  active_err <- if (is.null(w_err)) replicate(length(active), numeric(0), simplify = FALSE) else unname(w_err[!fixed])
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
    wg <- active[group] + vapply(active_err[group], function(v) if (length(v)) sum(v) else 0, numeric(1))
    if (owner == "gaussian") {
      mu <- vapply(laws[group], function(law) law$parameters$mean, 0)
      sd <- vapply(laws[group], function(law) law$parameters$sd, 0)
      reduced <- prior("normal", list(sum(wg * mu), sqrt(sum((wg * sd)^2))))
    } else {
      sd <- vapply(laws[group], function(law) law$parameters$scale, 0)
      reduced <- prior("t", list(0, sqrt(sum((wg * sd)^2)), laws[[index]]$parameters$df))
    }
    laws[[index]] <- reduced
    active[index] <- 1
    active_err[[index]] <- numeric(0)
    active[group[-1L]] <- 0
    for (g_i in group[-1L]) active_err[[g_i]] <- numeric(0)
  }
  nz <- active != 0 | lengths(active_err) > 0L
  laws <- laws[nz]
  active <- active[nz]
  active_err <- active_err[nz]
  list(point = FALSE, offset = offset, fixed_w = fixed_w, fixed_x = fixed_x,
       laws = laws, active = active, active_err = active_err, has_w_err = has_fixed_err)
}

# Evaluate a single continuous law plus exact fixed coordinates without
# losing sub-ULP endpoint distances to rounded (at - offset) / scale.
.single_law_probability <- function(law, scale, at, fixed_w = numeric(0), fixed_x = numeric(0),
                                    scale_err = numeric(0)) {
  if (inherits(law, "bt_mixture")) {
    components <- lapply(law$laws, .single_law_probability, scale = scale, at = at,
                         fixed_w = fixed_w, fixed_x = fixed_x, scale_err = scale_err)
    return(setNames(lapply(names(components[[1L]]), function(field) {
      Reduce(`+`, Map(function(part, w) w * part[[field]], components, law$probability))
    }), names(components[[1L]])))
  }
  ctx <- .law_context(law)
  scale_err <- unname(scale_err[scale_err != 0])
  se <- c(scale_err, scale)
  n_se <- length(se)
  fw_u <- unname(fixed_w)
  fx_u <- unname(fixed_x)
  offset <- .exact_dot_vec(fw_u, fx_u)
  if (ctx$point || scale == 0) {
    if (!length(scale_err)) {
      value <- if (scale == 0) offset else .exact_dot_vec(c(fw_u, scale), c(fx_u, law$lower))
      return(list(density = numeric(length(at)), below = as.numeric(value < at),
                  above = as.numeric(value > at), atom = as.numeric(value == at)))
    }
    n <- length(at)
    bel <- abv <- atm <- numeric(n)
    for (i in seq_len(n)) {
      res_i <- if (scale == 0) {
        .exact_sum_prods(c(fw_u, -1), c(fx_u, at[i]))
      } else {
        .exact_sum_prods(c(se, fw_u, -1), c(rep(law$lower, n_se), fx_u, at[i]))
      }
      bel[i] <- as.numeric(res_i < 0)
      abv[i] <- as.numeric(res_i > 0)
      atm[i] <- as.numeric(res_i == 0)
    }
    return(list(density = numeric(n), below = bel, above = abv, atom = atm))
  }
  n <- length(at)
  dens <- left <- right <- numeric(n)
  log_abs_s <- log(abs(scale))
  for (i in seq_len(n)) {
    t_i <- at[i]
    if (!is.finite(t_i)) {
      dens[i] <- 0
      left[i] <- as.numeric(if (scale > 0) t_i > 0 else t_i < 0)
      right[i] <- 1 - left[i]
      next
    }
    d_lo <- if (is.finite(law$lower)) {
      -.exact_sum_prods(c(se, fw_u, -1), c(rep(law$lower, n_se), fx_u, t_i)) / scale
    } else Inf
    d_hi <- if (is.finite(law$upper)) {
      .exact_sum_prods(c(se, fw_u, -1), c(rep(law$upper, n_se), fx_u, t_i)) / scale
    } else Inf
    if (is.finite(law$lower) && d_lo <= 0) {
      dens[i] <- if (d_lo == 0) exp(.law_log_density(ctx, law$lower) - log_abs_s) else 0
      left[i] <- 0
      right[i] <- 1
    } else if (is.finite(law$upper) && d_hi <= 0) {
      dens[i] <- if (d_hi == 0) exp(.law_log_density(ctx, law$upper) - log_abs_s) else 0
      left[i] <- 1
      right[i] <- 0
    } else {
      from_i <- -.exact_sum_prods(c(fw_u, -1), c(fx_u, t_i)) / scale
      if (length(scale_err) && is.finite(from_i) && from_i != 0) {
        res_f <- -.exact_sum_prods(c(se, fw_u, -1), c(rep(from_i, n_se), fx_u, t_i))
        from_i <- from_i + res_f / scale
      }
      dens[i] <- exp(.conv_log_density(law, ctx, from_i, d_lo, d_hi) - log_abs_s)
      tails_i <- .conv_law_tails(law, ctx, from_i, 1, d_lo, d_hi)
      left[i] <- tails_i$below
      right[i] <- tails_i$above
    }
  }
  list(density = dens, below = if (scale > 0) left else right,
       above = if (scale > 0) right else left, atom = numeric(n))
}

.deterministic_law_location <- function(law) {
  if (identical(law$distribution, "point")) return(law$parameters$location)
  if (inherits(law, "bt_mixture")) {
    active <- law$laws[law$probability > 0]
    if (!length(active)) return(NULL)
    locs <- lapply(active, .deterministic_law_location)
    if (any(vapply(locs, is.null, logical(1)))) return(NULL)
    first <- locs[[1L]]
    if (all(vapply(locs, identical, logical(1), first))) return(first)
  }
  NULL
}

# Evaluate the mixed prior on its actual support. A sign reversal changes
# the tail, a scale change changes the density, and neither changes atom mass.
bt_linear_probability <- function(model, weights, at, conditional = TRUE, event = NULL, offset = 0,
                                  weight_err = NULL) {
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .ordinate_error("Expected a finite threshold.")
  off <- .parse_offset(offset)
  states <- .linear_states(model, weights, conditional, event)
  we_in <- NULL
  if (!is.null(weight_err)) {
    we0 <- .parse_weight_err(model, weights, weight_err)
    we_in <- .fold_aliases_exp(model, weights, we0)$weight_err[names(states$weights)]
  }
  chart <- bt_linear_coordinates(model, states$weights, weight_err = we_in)
  w <- chart$weights
  we <- chart$weight_err
  ids <- names(w)
  component <- function(j) {
    on <- states$open[j, chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    evaluate <- function(laws) {
      red <- .reduce_linear_component(laws, w, on, chart, w_err = we)
      if (red$point) {
        if (isTRUE(red$has_w_err)) {
          res <- .exact_sum_prods(c(red$fixed_w, off$w, -1), c(red$fixed_x, off$x, at))
          return(c(density = 0, below = as.numeric(res < 0), above = as.numeric(res > 0),
                   atom = as.numeric(res == 0)))
        }
        val <- if (length(off$w)) .exact_dot_vec(c(red$fixed_w, off$w), c(red$fixed_x, off$x)) else red$offset
        return(c(density = 0, below = as.numeric(val < at), above = as.numeric(val > at),
                 atom = as.numeric(val == at)))
      }
      fw <- c(red$fixed_w, off$w)
      fx <- c(red$fixed_x, off$x)
      if (length(red$laws) == 1L) {
        return(unlist(.single_law_probability(red$laws[[1L]], unname(red$active), at, fw, fx,
                                              scale_err = red$active_err[[1L]]), use.names = TRUE))
      }
      if (length(red$laws) == 2L) {
        return(.convolve_pair(red$laws, red$active, at, fixed_w = fw, fixed_x = fx,
                              w_err = red$active_err))
      }
      .model_stop("This combination requires a higher-dimensional prior integral.",
                  "BayesTools_linear_target_unavailable")
    }
    Reduce(`+`, lapply(bt_components(laws), function(case) case$probability * evaluate(case$laws)))
  }
  values <- vapply(seq_len(nrow(states$open)), component, numeric(4))
  as.list(drop(values %*% states$probability))
}

.partition_cells <- function(bel_v, abv_v, atm_v) {
  m <- length(bel_v)
  if (m == 0L) return(1)
  if (any(!is.finite(bel_v)) || any(!is.finite(abv_v)) || any(!is.finite(atm_v)) ||
      any(bel_v < -1e-9 | bel_v > 1 + 1e-9) ||
      any(abv_v < -1e-9 | abv_v > 1 + 1e-9) ||
      any(atm_v < -1e-9 | atm_v > 1 + 1e-9) ||
      any(abs(bel_v + abv_v + atm_v - 1) > 1e-5)) {
    .ordinate_error("The prior partition probabilities could not be resolved consistently.")
  }
  mass <- numeric(2L * m + 1L)
  mass[1L] <- max(0, bel_v[1L])
  for (i in seq_len(m)) {
    mass[2L * i] <- max(0, atm_v[i])
    if (i < m) {
      left_diff <- bel_v[i + 1L] - (bel_v[i] + atm_v[i])
      right_diff <- abv_v[i] - (abv_v[i + 1L] + atm_v[i + 1L])
      if (left_diff < -1e-5 || right_diff < -1e-5) {
        .ordinate_error("The prior partition probabilities are not monotone across thresholds.")
      }
      cell <- if (abv_v[i] < bel_v[i + 1L]) right_diff else left_diff
      mass[2L * i + 1L] <- max(0, cell)
    }
  }
  mass[2L * m + 1L] <- max(0, abv_v[m])
  if (abs(sum(mass) - 1) > 1e-5) {
    .ordinate_error("The prior partition probabilities do not sum to one.")
  }
  mass
}

# Compute exact 2*m + 1 disjoint cell probabilities (-Inf, t_1), {t_1}, ..., (t_m, Inf)
# inside each atomic gate/mixture component before applying mixture weights.
# When separate_atoms = TRUE, return continuous cell masses and discrete point-mass
# states separately so callers combining differently scaled leaves can evaluate each
# structural atom in each leaf's original coordinates.
bt_linear_partition <- function(model, weights, thresholds, conditional = TRUE, event = NULL,
                                separate_atoms = FALSE, eval_weights = NULL, offset = 0,
                                boundary_specs = NULL, eval_offsets = NULL, weight_err = NULL) {
  if (!is.logical(separate_atoms) || length(separate_atoms) != 1L || is.na(separate_atoms)) {
    .ordinate_error("Expected a logical flag for separate_atoms.")
  }
  if (!is.null(eval_weights) && !is.list(eval_weights)) {
    .ordinate_error("Expected a list of named weight vectors for eval_weights.")
  }
  if (!is.null(eval_offsets)) {
    if (!is.list(eval_offsets) || is.null(eval_weights) || length(eval_offsets) != length(eval_weights)) {
      .ordinate_error("Expected eval_offsets to be a list matching eval_weights.")
    }
    eval_offsets <- lapply(eval_offsets, .parse_offset)
  }
  off <- .parse_offset(offset)
  use_specs <- !is.null(boundary_specs)
  if (use_specs) {
    if (!is.list(boundary_specs)) .ordinate_error("Expected a list of boundary specifications.")
    m <- length(boundary_specs)
  } else {
    if (!is.numeric(thresholds) || any(!is.finite(thresholds))) {
      .ordinate_error("Expected finite numeric thresholds.")
    }
    m <- length(thresholds)
    if (m > 1L && any(diff(thresholds) <= 0)) {
      .ordinate_error("Expected strictly increasing thresholds.")
    }
  }
  if (m == 0L && !separate_atoms) return(1)
  states <- .linear_states(model, weights, conditional, event)
  we_in <- NULL
  if (!is.null(weight_err)) {
    we0 <- .parse_weight_err(model, weights, weight_err)
    we_in <- .fold_aliases_exp(model, weights, we0)$weight_err[names(states$weights)]
  }
  chart <- bt_linear_coordinates(model, states$weights, weight_err = we_in)
  w <- chart$weights
  we <- chart$weight_err
  ids <- names(w)
  leaf_charts <- if (!is.null(eval_weights)) {
    lapply(eval_weights, function(ew) bt_linear_coordinates(model, ew))
  }
  spec_charts <- spec_offs <- spec_ats <- spec_flips <- NULL
  if (use_specs && m > 0L) {
    allowed_fields <- c("weights", "weight_err", "at", "offset", "flip")
    w_decl <- states$weights
    d_ids <- names(w_decl)
    wd_ref <- w_decl[d_ids]
    pk_decl <- which.max(abs(wd_ref))
    has_nz_reduced <- any(w != 0)
    pk_ref <- if (has_nz_reduced) which.max(abs(w)) else NA_integer_
    nz_r <- w != 0
    spec_raw_w <- vector("list", m)
    spec_raw_we <- vector("list", m)
    spec_raw_at <- vector("list", m)
    spec_raw_off <- vector("list", m)
    spec_raw_flip <- vector("list", m)
    for (i in seq_len(m)) {
      sp <- boundary_specs[[i]]
      if (!is.list(sp)) {
        .ordinate_error("Each boundary specification must be a list with weights and at.")
      }
      nms <- names(sp)
      if (is.null(nms) || anyNA(nms) || any(!nzchar(nms)) || anyDuplicated(nms) ||
          !all(nms %in% allowed_fields) || !all(c("weights", "at") %in% nms)) {
        .ordinate_error("Each boundary specification must have unique valid fields including weights and at.")
      }
      sw <- sp[["weights", exact = TRUE]]
      sa <- sp[["at", exact = TRUE]]
      if (is.null(sw) || is.null(sa)) {
        .ordinate_error("Each boundary specification must be a list with weights and at.")
      }
      if (!is.numeric(sw) || !is.null(dim(sw)) || !length(sw) || !.valid_ids(names(sw)) ||
          !all(names(sw) %in% names(model$priors)) || any(!is.finite(sw))) {
        .ordinate_error("Each boundary specification must supply finite weights on declared coordinates.")
      }
      swe <- sp[["weight_err", exact = TRUE]]
      spec_raw_w[[i]] <- sw
      if (!is.null(swe)) spec_raw_we[[i]] <- .parse_weight_err(model, sw, swe)
      spec_raw_at[[i]] <- sa
      so <- sp[["offset", exact = TRUE]]
      if (!is.null(so)) spec_raw_off[[i]] <- so
      sf <- sp[["flip", exact = TRUE]]
      if (!is.null(sf)) spec_raw_flip[[i]] <- sf
    }
    spec_decl <- vector("list", m)
    spec_decl_err <- vector("list", m)
    for (i in seq_len(m)) {
      sw <- spec_raw_w[[i]]
      we0 <- spec_raw_we[[i]]
      folded_s <- .fold_aliases_exp(model, sw, we0)
      wd <- folded_s$weights
      wed <- folded_s$weight_err
      nz_s <- wd != 0 | (if (is.null(wed)) FALSE else lengths(wed) > 0L)
      wd <- wd[nz_s]
      if (!is.null(wed)) wed <- wed[nz_s]
      if (!length(wd) || !setequal(names(wd), d_ids)) {
        .ordinate_error("Each boundary specification must match the reference coordinates.")
      }
      spec_decl[[i]] <- wd[d_ids]
      if (!is.null(wed)) spec_decl_err[[i]] <- wed[d_ids]
    }
    spec_charts <- lapply(seq_len(m), function(i) {
      ch <- bt_linear_coordinates(model, spec_decl[[i]], weight_err = spec_decl_err[[i]])
      if (!setequal(names(ch$weights), ids)) {
        .ordinate_error("Each boundary specification must match the reference coordinates.")
      }
      ch
    })
    spec_offs <- lapply(spec_raw_off, function(o) .parse_offset(if (is.null(o)) 0 else o))
    spec_ats <- vapply(spec_raw_at, function(sa) {
      if (!is.numeric(sa) || length(sa) != 1L || !is.finite(sa)) {
        .ordinate_error("Expected finite numeric boundary thresholds.")
      }
      sa
    }, numeric(1))
    spec_flips <- vapply(spec_raw_flip, function(fl) {
      if (is.null(fl)) fl <- FALSE
      if (!is.logical(fl) || length(fl) != 1L || is.na(fl)) {
        .ordinate_error("Expected a logical flag for boundary specification flip.")
      }
      fl
    }, logical(1))
    spec_pivs <- numeric(m)
    spec_piv_errs <- replicate(m, numeric(0), simplify = FALSE)
    for (i in seq_len(m)) {
      wd_i <- spec_decl[[i]]
      ratio_d <- unname(wd_i[pk_decl] / wd_ref[pk_decl])
      exp_sign <- if (spec_flips[i]) -1 else 1
      if (!is.finite(ratio_d) || ratio_d == 0 || sign(ratio_d) != exp_sign) {
        .ordinate_error("Boundary specification flip does not match the sign of its weights relative to weights.")
      }
      scaled_d <- ratio_d * wd_ref
      if (any(sign(wd_i) != sign(scaled_d)) ||
          any(abs(wd_i - scaled_d) > 1e-12 * pmax(abs(wd_i), abs(scaled_d)))) {
        .ordinate_error("Each boundary specification must lie on the same scalar direction as weights.")
      }
      w_i <- spec_charts[[i]]$weights[ids]
      we_i <- spec_charts[[i]]$weight_err
      if (has_nz_reduced) {
        if (w_i[pk_ref] == 0) {
          .ordinate_error("Each boundary specification must lie on the same scalar direction as weights.")
        }
        ratio_r <- unname(w_i[pk_ref] / w[pk_ref])
        if (!is.finite(ratio_r) || sign(ratio_r) != exp_sign) {
          .ordinate_error("Boundary specification flip does not match the sign of its weights relative to weights.")
        }
        scaled_r <- ratio_r * w[nz_r]
        if (any(sign(w_i[nz_r]) != sign(scaled_r)) ||
            any(abs(w_i[nz_r] - scaled_r) > 1e-12 * pmax(abs(w_i[nz_r]), abs(scaled_r)))) {
          .ordinate_error("Each boundary specification must lie on the same scalar direction as weights.")
        }
        spec_pivs[i] <- unname(w_i[pk_ref])
        if (!is.null(we_i) && length(we_i[[ids[pk_ref]]])) spec_piv_errs[[i]] <- we_i[[ids[pk_ref]]]
      } else {
        if (any(w_i != 0)) {
          .ordinate_error("Each boundary specification must lie on the same scalar direction as weights.")
        }
        spec_pivs[i] <- unname(wd_i[pk_decl])
        if (!is.null(spec_decl_err[[i]]) && length(spec_decl_err[[i]][[pk_decl]])) {
          spec_piv_errs[[i]] <- spec_decl_err[[i]][[pk_decl]]
        }
      }
    }
    if (m > 1L) {
      cmp_spec <- function(i, j) {
        s1 <- if (spec_flips[i]) -1 else 1
        s2 <- if (spec_flips[j]) -1 else 1
        p1 <- abs(spec_pivs[i]); p2 <- abs(spec_pivs[j])
        e1 <- sign(spec_pivs[i]) * spec_piv_errs[[i]]
        e2 <- sign(spec_pivs[j]) * spec_piv_errs[[j]]
        sp_p <- 2^(-floor(log2(max(p1, p2))))
        p1_t <- c(p1 * sp_p, if (length(e1)) e1 * sp_p)
        p2_t <- c(p2 * sp_p, if (length(e2)) e2 * sp_p)
        o1 <- spec_offs[[i]]; o2 <- spec_offs[[j]]
        av <- abs(c(spec_ats[i], spec_ats[j], o1$w * o1$x, o2$w * o2$x))
        av <- av[is.finite(av) & av > 0]
        sv <- if (length(av)) 2^(-floor(log2(max(av)))) else 1
        split_c <- 134217729
        ws <- c(s1 * p2_t, -s2 * p1_t)
        xs <- c(rep(spec_ats[i] * sv, length(p2_t)), rep(spec_ats[j] * sv, length(p1_t)))
        add_s <- function(mult_vec, ow, ox) {
          for (mult in mult_vec) {
            if (mult == 0) next
            for (k in seq_along(ow)) {
              eb <- if (ow[k] != 0) floor(log2(abs(ow[k]))) else 0
              bks <- ow[k] * 2^(-eb)
              xks <- ox[k] * (sv * 2^eb)
              pab <- mult * bks
              ca <- split_c * mult; ah <- ca - (ca - mult); al <- mult - ah
              cb <- split_c * bks; bh <- cb - (cb - bks); bl <- bks - bh
              eab <- ((ah * bh - pab) + ah * bl + al * bh) + al * bl
              if (!is.finite(eab)) eab <- 0
              ws <<- c(ws, pab, eab)
              xs <<- c(xs, xks, xks)
            }
          }
        }
        add_s(-s1 * p2_t, o1$w, o1$x)
        add_s(s2 * p1_t, o2$w, o2$x)
        .exact_sum_prods(ws, xs)
      }
      for (i in seq_len(m - 1L)) {
        if (cmp_spec(i, i + 1L) >= 0) {
          .ordinate_error("Expected strictly increasing boundary specifications.")
        }
      }
    }
  }
  resolve_eval_coord <- function(lc, cid, open_row, locs) {
    if (cid %in% ids && !(cid %in% names(chart$ordered) && w[[cid]] == 0)) {
      return(locs[[cid]])
    }
    g_id <- lc$groups[[cid]]
    if (g_id %in% names(open_row)) {
      loc_c <- .deterministic_law_location(if (open_row[[g_id]]) lc$priors[[cid]] else lc$nulls[[cid]])
      if (!is.null(loc_c)) return(loc_c)
    } else if (!(g_id %in% names(model$gates))) {
      loc_c <- .deterministic_law_location(lc$priors[[cid]])
      if (!is.null(loc_c)) return(loc_c)
    } else {
      loc_on <- .deterministic_law_location(lc$priors[[cid]])
      loc_off <- .deterministic_law_location(lc$nulls[[cid]])
      if (!is.null(loc_on) && !is.null(loc_off) && identical(loc_on, loc_off)) {
        return(loc_on)
      }
    }
    .ordinate_error("An eval_weights contrast is not deterministic at a reference atom.")
  }
  mass <- numeric(2L * m + 1L)
  atoms <- list()
  for (j in seq_len(nrow(states$open))) {
    open_row <- setNames(as.logical(states$open[j, ]), colnames(states$open))
    on <- open_row[chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    for (case in bt_components(laws)) {
      wt <- states$probability[j] * case$probability
      if (wt <= 0) next
      red <- .reduce_linear_component(case$laws, w, on, chart, w_err = we)
      if (red$point) {
        if (separate_atoms) {
          locs <- setNames(vapply(case$laws, function(law) law$parameters$location, numeric(1)), ids)
          entry <- list(probability = wt, locations = locs)
          if (!is.null(leaf_charts)) {
            entry$values <- vapply(seq_along(leaf_charts), function(k_l) {
              lc <- leaf_charts[[k_l]]
              off_l <- if (is.null(eval_offsets)) 0 else eval_offsets[[k_l]]
              wi <- lc$weights
              active_wi <- wi[wi != 0]
              if (!length(active_wi)) return(.exact_dot_vec(numeric(0), numeric(0), offset = off_l))
              coord_vals <- vapply(names(active_wi), resolve_eval_coord, numeric(1),
                                   lc = lc, open_row = open_row, locs = locs)
              .exact_dot_vec(active_wi, coord_vals, offset = off_l)
            }, numeric(1))
          }
          atoms[[length(atoms) + 1L]] <- entry
        } else if (use_specs) {
          bel_v <- abv_v <- atm_v <- numeric(m)
          for (i in seq_len(m)) {
            sc_i <- spec_charts[[i]]
            w_i <- sc_i$weights[ids]
            we_i <- if (is.null(sc_i$weight_err)) NULL else sc_i$weight_err[ids]
            red_i <- .reduce_linear_component(case$laws, w_i, on, sc_i, w_err = we_i)
            if (isTRUE(red_i$has_w_err)) {
              res_i <- .exact_sum_prods(c(red_i$fixed_w, spec_offs[[i]]$w, -1),
                                        c(red_i$fixed_x, spec_offs[[i]]$x, spec_ats[i]))
              b_i <- as.numeric(res_i < 0)
              a_i <- as.numeric(res_i > 0)
              atm_v[i] <- as.numeric(res_i == 0)
            } else {
              val_i <- .exact_dot_vec(red_i$fixed_w, red_i$fixed_x, offset = spec_offs[[i]])
              b_i <- as.numeric(val_i < spec_ats[i])
              a_i <- as.numeric(val_i > spec_ats[i])
              atm_v[i] <- as.numeric(val_i == spec_ats[i])
            }
            bel_v[i] <- if (spec_flips[i]) a_i else b_i
            abv_v[i] <- if (spec_flips[i]) b_i else a_i
          }
          mass <- mass + wt * .partition_cells(bel_v, abv_v, atm_v)
        } else if (isTRUE(red$has_w_err)) {
          bel_v <- abv_v <- atm_v <- numeric(m)
          for (i in seq_len(m)) {
            res_i <- .exact_sum_prods(c(red$fixed_w, off$w, -1), c(red$fixed_x, off$x, thresholds[i]))
            bel_v[i] <- as.numeric(res_i < 0)
            abv_v[i] <- as.numeric(res_i > 0)
            atm_v[i] <- as.numeric(res_i == 0)
          }
          mass <- mass + wt * .partition_cells(bel_v, abv_v, atm_v)
        } else {
          val <- .exact_dot_vec(red$fixed_w, red$fixed_x, offset = off)
          mass <- mass + wt * .partition_cells(
            as.numeric(val < thresholds),
            as.numeric(val > thresholds),
            as.numeric(val == thresholds)
          )
        }
      } else if (m == 0L) {
        mass[1L] <- mass[1L] + wt
      } else if (length(red$laws) > 2L) {
        .model_stop("This combination requires a higher-dimensional prior integral.",
                    "BayesTools_linear_target_unavailable")
      } else if (use_specs) {
        bel_v <- abv_v <- numeric(m)
        for (i in seq_len(m)) {
          sc_i <- spec_charts[[i]]
          w_i <- sc_i$weights[ids]
          we_i <- if (is.null(sc_i$weight_err)) NULL else sc_i$weight_err[ids]
          red_i <- .reduce_linear_component(case$laws, w_i, on, sc_i, w_err = we_i)
          if (red_i$point || length(red_i$laws) > 2L) {
            .ordinate_error("Boundary specification does not match the continuous component.")
          }
          fw_i <- c(red_i$fixed_w, spec_offs[[i]]$w)
          fx_i <- c(red_i$fixed_x, spec_offs[[i]]$x)
          if (length(red_i$laws) == 1L) {
            p <- .single_law_probability(red_i$laws[[1L]], unname(red_i$active), spec_ats[i], fw_i, fx_i,
                                         scale_err = red_i$active_err[[1L]])
            b_i <- p$below[1L]; a_i <- p$above[1L]
          } else {
            p <- .convolve_pair(red_i$laws, red_i$active, spec_ats[i], need = "probability",
                                fixed_w = fw_i, fixed_x = fx_i, w_err = red_i$active_err)
            b_i <- p[["below"]]; a_i <- p[["above"]]
          }
          if (spec_flips[i]) {
            bel_v[i] <- a_i
            abv_v[i] <- b_i
          } else {
            bel_v[i] <- b_i
            abv_v[i] <- a_i
          }
        }
        mass <- mass + wt * .partition_cells(bel_v, abv_v, numeric(m))
      } else if (length(red$laws) == 1L) {
        fw <- c(red$fixed_w, off$w)
        fx <- c(red$fixed_x, off$x)
        p <- .single_law_probability(red$laws[[1L]], unname(red$active), thresholds, fw, fx,
                                     scale_err = red$active_err[[1L]])
        mass <- mass + wt * .partition_cells(p$below, p$above, p$atom)
      } else {
        fw <- c(red$fixed_w, off$w)
        fx <- c(red$fixed_x, off$x)
        bel_v <- abv_v <- numeric(m)
        for (i in seq_len(m)) {
          p <- .convolve_pair(red$laws, red$active, thresholds[i], need = "probability",
                              fixed_w = fw, fixed_x = fx, w_err = red$active_err)
          bel_v[i] <- p[["below"]]
          abv_v[i] <- p[["above"]]
        }
        mass <- mass + wt * .partition_cells(bel_v, abv_v, numeric(m))
      }
    }
  }
  if (separate_atoms) return(list(continuous = mass, atoms = atoms))
  mass
}
