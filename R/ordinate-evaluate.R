bt_ordinate_plan <- function(x, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                             lower = -Inf, upper = Inf, inverse = NULL,
                             direct = FALSE, stratum = NULL,
                             normalization_chart = "tangent") {
  if (!is.character(normalization_chart) || length(normalization_chart) != 1L ||
      !normalization_chart %in% c("tangent", "logistic")) {
    .ordinate_error("Unknown normalization chart.")
  }
  if (!is.null(inverse) && !is.function(inverse)) {
    .ordinate_error("A coordinate inverse must be a function.")
  }
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) == 0L || any(!is.finite(x))) {
    .ordinate_error("Invalid draw, chain or evaluation identities.")
  }
  n <- length(x)
  bounds <- function(y) {
    if (!is.numeric(y) || !is.null(dim(y)) || !length(y) %in% c(1L, n) || anyNA(y)) {
      .ordinate_error("Supply a scalar or one bound per draw.")
    }
    rep_len(y, n)
  }
  lower <- bounds(lower)
  upper <- bounds(upper)
  if (any(lower >= upper | x < lower | x > upper)) {
    .ordinate_error("Draws do not satisfy declared support.")
  }
  if (!is.logical(direct) || !is.null(dim(direct)) || !length(direct) %in% c(1L, n) || anyNA(direct)) {
    .ordinate_error("Invalid direct evaluation mask.")
  }
  direct <- rep_len(direct, n)
  if (!is.null(stratum) && (!is.null(dim(stratum)) || length(stratum) != n || anyNA(stratum))) {
    .ordinate_error("Invalid stratum vector.")
  }
  if (any(direct) && !is.function(inverse)) {
    .ordinate_error("Direct ordinate rows require an inverse returning log_density.")
  }
  if (!is.null(gaussian)) {
    if (!is.matrix(gaussian) || !is.numeric(gaussian) || !all(dim(gaussian) == c(n, 2L))) {
      .ordinate_error("Provide two Gaussian columns, mean and SD, per draw.")
    }
    exact <- !is.na(gaussian[, 1L])
    if (any(is.nan(gaussian)) || any(exact != !is.na(gaussian[, 2L])) ||
        any(!is.finite(gaussian[exact, ])) || any(gaussian[exact, 2L] <= 0)) {
      .ordinate_error("Missing or invalid conditional row law.")
    }
  } else {
    exact <- rep(FALSE, n)
  }
  if (any(!direct & !exact) && !is.function(log_kernel)) {
    .ordinate_error("Missing or invalid conditional row law.")
  }
  if (!is.null(nuisance)) {
    if (!is.matrix(nuisance) || !is.numeric(nuisance) || nrow(nuisance) != n ||
        any(!is.finite(nuisance))) {
      .ordinate_error("Invalid nuisance matrix.")
    }
  }
  structure(
    list(
      x = as.numeric(x),
      log_kernel = log_kernel,
      gaussian = gaussian,
      nuisance = nuisance,
      lower = lower,
      upper = upper,
      inverse = inverse,
      direct = direct,
      stratum = stratum,
      normalization_chart = normalization_chart
    ),
    class = "bt_ordinate_plan"
  )
}

bt_ordinate <- function(x, at, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                        lower = -Inf, upper = Inf, chain = rep(1L, length(x)),
                        ids = seq_along(x), method = "qCMDE", control = NULL,
                        population = NULL, inverse = NULL, normalization_chart = "tangent",
                        direct = FALSE, stratum = NULL) {
  if (inherits(x, "bt_ordinate_plan")) {
    if (!missing(log_kernel) || !missing(gaussian) || !missing(nuisance) ||
        !missing(lower) || !missing(upper) || !missing(inverse) ||
        !missing(normalization_chart) || !missing(direct) || !missing(stratum)) {
      .ordinate_error("Do not supply plan fields separately when passing a bt_ordinate_plan.")
    }
    plan <- x
    x <- plan$x
    log_kernel <- plan$log_kernel
    gaussian <- plan$gaussian
    nuisance <- plan$nuisance
    lower <- plan$lower
    upper <- plan$upper
    inverse <- plan$inverse
    direct <- plan$direct
    stratum <- plan$stratum
    normalization_chart <- plan$normalization_chart
  }
  control <- bt_density_control(method, control)
  plan <- bt_ordinate_plan(
    x = x, log_kernel = log_kernel, gaussian = gaussian, nuisance = nuisance,
    lower = lower, upper = upper, inverse = inverse, direct = direct,
    stratum = stratum, normalization_chart = normalization_chart
  )
  x <- plan$x
  log_kernel <- plan$log_kernel
  gaussian <- plan$gaussian
  nuisance <- plan$nuisance
  lower <- plan$lower
  upper <- plan$upper
  inverse <- plan$inverse
  direct_mask <- plan$direct
  stratum <- plan$stratum
  normalization_chart <- plan$normalization_chart
  n <- length(x)
  vector <- function(v) is.numeric(v) && is.null(dim(v)) && length(v) > 0L && all(is.finite(v))
  if (!vector(at) || !vector(ids) || length(ids) != n ||
      anyDuplicated(ids) || any(ids != floor(ids)) || any(ids < 1) ||
      !vector(chain) || length(chain) != n) .ordinate_error("Invalid draw, chain or evaluation identities.")
  if (is.null(gaussian)) gaussian <- matrix(NA_real_, n, 2L)
  exact <- !is.na(gaussian[, 1L])
  if (is.null(nuisance)) nuisance <- matrix(numeric(), n, 0L)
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
  all_direct <- all(direct_mask)
  rows <- .ordinate_subset(ids, control$samples)
  size <- length(rows)
  dr_sel <- direct_mask[rows]
  log_mass <- error <- numeric(size)
  closed <- (!dr_sel) & exact[rows]
  if (any(closed)) {
    r <- rows[closed]
    log_mass[closed] <- .log_normal_interval(lower[r], upper[r], gaussian[r, 1L], gaussian[r, 2L])
  }
  points <- 0L
  need_int <- (!dr_sel) & (!closed)
  if (any(need_int)) {
    r_all <- rows[need_int]
    st_r <- if (is.null(stratum)) rep(1L, length(r_all)) else stratum[r_all]
    lm_all <- err_all <- numeric(length(r_all))
    for (st_val in unique(st_r)) {
      loc_idx <- which(st_r == st_val)
      r <- r_all[loc_idx]
      x_pool <- if (is.null(stratum)) x[!direct_mask] else x[!direct_mask & stratum == st_val]
      scale <- stats::sd(x_pool)
      if (!is.finite(scale) || scale <= 0) .ordinate_error("Continuous target has no usable spread.")
      normalized <- .ordinate_integrate(kernel, r, x[r], rep(scale, length(r)), lower[r], upper[r], control, normalization_chart, method = method)
      lm_r <- normalized$log_mass
      err_r <- normalized$error
      points <- max(points, normalized$points)
      # Tail draws far from the marginal bulk or near a sharp conditional peak
      # (e.g. tau | retained random effects near 0) can compress the peak into a
      # tiny fraction of the tangent/logistic chart; adaptively retry only flagged
      # rows so one draw does not reject an otherwise clean ordinate.
      bad <- which(!is.finite(err_r) | err_r >= 0.025)
      if (length(bad)) {
        med <- stats::median(x_pool)
        retry_one <- function(idx, center_vec, scale_vec, ctrl) {
          res <- tryCatch(
            .ordinate_integrate(kernel, r[idx], center_vec, scale_vec,
                                lower[r[idx]], upper[r[idx]], ctrl, normalization_chart, method = method),
            error = function(e) NULL
          )
          if (is.null(res)) return(invisible(NULL))
          better <- is.finite(res$log_mass) &
            ((!is.finite(err_r[idx]) & is.finite(res$error)) | (res$error < err_r[idx]))
          if (any(better)) {
            lm_r[idx[better]] <<- res$log_mass[better]
            err_r[idx[better]] <<- res$error[better]
          }
          invisible(NULL)
        }
        wide_sc <- pmax(scale, abs(x[r[bad]] - med))
        if (any(wide_sc > scale)) retry_one(bad, x[r[bad]], wide_sc, control)
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) retry_one(bad, rep(med, length(bad)), rep(scale, length(bad)), control)
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) retry_one(bad, x[r[bad]], rep(0.25 * scale, length(bad)), control)
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) {
          # Estimate local conditional scale from 3-point curvature and distance
          # to any finite support boundary so sharp near-boundary peaks resolve.
          rb <- r[bad]
          xb <- x[rb]
          lob <- lower[rb]
          hib <- upper[rb]
          d_bound <- pmin(xb - lob, hib - xb)
          h <- pmin(0.05 * scale, ifelse(is.finite(d_bound) & d_bound > 0, 0.25 * d_bound, 0.05 * scale))
          loc_sc <- ifelse(is.finite(d_bound) & d_bound > 0 & d_bound < scale, 0.25 * d_bound, 0.02 * scale)
          ok_h <- is.finite(h) & h > 0 & (xb - h > lob) & (xb + h < hib)
          if (any(ok_h)) {
            idx_h <- which(ok_h)
            rh <- rb[idx_h]
            xh <- xb[idx_h]
            hh <- h[idx_h]
            f_vals <- tryCatch(
              kernel(c(rh, rh, rh), c(xh - hh, xh, xh + hh)),
              error = function(e) NULL
            )
            if (!is.null(f_vals) && length(f_vals) == 3L * length(idx_h)) {
              m_h <- length(idx_h)
              curv <- -(f_vals[(2L * m_h + 1L):(3L * m_h)] - 2 * f_vals[(m_h + 1L):(2L * m_h)] + f_vals[seq_len(m_h)]) / (hh * hh)
              use_c <- is.finite(curv) & curv > 0
              if (any(use_c)) loc_sc[idx_h[use_c]] <- 1 / sqrt(curv[use_c])
            }
          }
          loc_sc <- pmax(1e-8 * scale, pmin(scale, loc_sc))
          retry_one(bad, xb, loc_sc, control)
          bad <- which(!is.finite(err_r) | err_r >= 0.025)
          if (length(bad)) {
            ctrl_fine <- control
            ctrl_fine$normalization_points <- min(2048L, max(512L, 2L * as.integer(points)))
            rb2 <- r[bad]
            xb2 <- x[rb2]
            d2 <- pmin(xb2 - lower[rb2], upper[rb2] - xb2)
            sc2 <- pmax(1e-8 * scale, ifelse(is.finite(d2) & d2 > 0 & d2 < scale, 0.25 * d2, pmax(scale, abs(xb2 - med))))
            retry_one(bad, xb2, sc2, ctrl_fine)
          }
        }
      }
      lm_all[loc_idx] <- lm_r
      err_all[loc_idx] <- err_r
    }
    log_mass[need_int] <- lm_all
    error[need_int] <- err_all
  }
  fallback <- 0L
  if (all_direct || all(dr_sel)) {
    adjustment <- numeric(size)
    check <- 0
  } else if (method == "qCMDE") {
    adjustment <- -log_mass
    check <- max(error)
  } else {
    nd_all <- which(!direct_mask)
    proposal <- .chen_weight(x[nd_all], nuisance[nd_all, , drop = FALSE],
                             lower[nd_all], upper[nd_all],
                             stratum = if (is.null(stratum)) NULL else stratum[nd_all])
    fallback <- proposal$fallback
    log_w_all <- rep(0, n)
    log_w_all[nd_all] <- proposal$log_weight
    adjustment <- numeric(size)
    nd_sel <- which(!dr_sel)
    baseline <- kernel(rows[nd_sel], x[rows[nd_sel]])
    if (any(!is.finite(baseline))) .ordinate_error("Nonfinite sampled joint log density.")
    adjustment[nd_sel] <- log_w_all[rows[nd_sel]] - baseline
    # The integral of each importance-weighted row equals w(x)/p(x|nuisance).
    # Exclude direct rows that bypass proposal weighting via map$log_density.
    check <- abs(mean(exp(adjustment[nd_sel] + log_mass[nd_sel])) - 1)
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
  extra_quad_err <- 0
  used_direct <- FALSE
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
      if (!is.null(map$quadrature_error)) {
        qe <- map$quadrature_error
        if (length(qe)) extra_quad_err <<- max(extra_quad_err, qe, na.rm = TRUE)
      }
      use <- is.finite(map$log_jacobian)
      terms <- rep(-Inf, size)
      if (any(use)) {
        has_ld <- !is.null(map$log_density)
        row_direct <- if (has_ld) {
          ld <- map$log_density
          if (!is.numeric(ld) || length(ld) != size || any(ld[use] == Inf, na.rm = TRUE)) {
            .ordinate_error("Invalid direct log density values.")
          }
          use & !is.na(ld)
        } else rep(FALSE, size)
        if (any(row_direct)) {
          used_direct <<- TRUE
          terms[row_direct] <- map$log_density[row_direct]
        }
        rem <- use & !row_direct
        if (any(rem & dr_sel)) {
          .ordinate_error("Direct ordinate rows must return log_density.")
        }
        if (any(rem)) {
          if (!is.null(map$log_kernel)) {
            lk <- map$log_kernel
            if (!is.numeric(lk) || length(lk) != size || any(lk[rem] == Inf, na.rm = TRUE)) {
              .ordinate_error("Invalid inverse log kernel values.")
            }
            has_lk <- rem & !is.na(lk)
            no_lk <- rem & is.na(lk)
            if (any(has_lk)) terms[has_lk] <- lk[has_lk] + adjustment[has_lk] + map$log_jacobian[has_lk]
            if (any(no_lk)) terms[no_lk] <- kernel(rows[no_lk], map$value[no_lk]) + adjustment[no_lk] + map$log_jacobian[no_lk]
          } else {
            terms[rem] <- kernel(rows[rem], map$value[rem]) + adjustment[rem] + map$log_jacobian[rem]
          }
        }
      }
    }
    finite <- is.finite(terms)
    if (!any(finite)) {
      return(c(ordinate = 0, log_ordinate = -Inf, relative = NA_real_, ess = NA_real_,
               batch_var = 0, between_var = 0,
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
      var_scale <- exp(2 * peak)
    } else if (mass < 1) {
      precision["relative"] <- branch + mass_mcse
      var_scale <- (mass * exp(peak))^2
    } else {
      var_scale <- exp(2 * peak)
    }
    sampling <- if (size == n) 0 else sqrt((1 - size / n) * stats::var(scaled) / size) / mean(scaled)
    c(ordinate = exp(log_value), log_ordinate = log_value,
      relative = unname(precision["relative"]), ess = unname(precision["ess"]),
      batch_var = unname(precision["batch_var"]) * var_scale,
      between_var = unname(precision["between_var"]) * var_scale,
      share = max(scaled) / sum(scaled), finite = sum(finite), sampling = sampling, branch = branch)
  }, numeric(10))
  quad_change <- max(c(error, extra_quad_err), na.rm = TRUE)
  norm_err <- max(check, extra_quad_err, na.rm = TRUE)
  list(values = unname(stats["ordinate", ]), log_values = unname(stats["log_ordinate", ]),
       active_mass = mass, active_mass_relative_mcse = mass_mcse, uncertainty_scope = scope,
       active_branch_relative_mcse = unname(stats["branch", ]),
       relative_mcse = unname(stats["relative", ]), ess = unname(stats["ess", ]),
       batch_variance = unname(stats["batch_var", ]),
       between_variance = unname(stats["between_var", ]),
       max_weight_share = unname(stats["share", ]), finite_terms = unname(stats["finite", ]),
       sampling_relative_mcse = unname(stats["sampling", ]), method = method, ids = ids[rows],
       normalization_relative_error = norm_err, quadrature_relative_change = quad_change,
       exact = all(closed) && !used_direct, normalization_chart = normalization_chart,
       n_weight_fallbacks = fallback, normalization_points = points)
}

