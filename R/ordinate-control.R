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
.chen_weight <- function(x, nuisance, lo, hi, stratum = NULL) {
  type <- ifelse(is.finite(lo), 1L, 0L) + ifelse(is.finite(hi), 2L, 0L)
  keys <- if (is.null(stratum)) as.character(type) else paste(type, stratum, sep = ":")
  log_w <- rep(-Inf, length(x))
  fallback <- 0L
  for (key in unique(keys)) {
    i <- which(keys == key)
    kind <- type[i[1L]]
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
# without clipping any parameter. Use embedded composite Gauss-Kronrod G7-K15
# rules so coarse and fine estimates share all evaluations, refining only
# flagged rows when the caller leaves normalization_points automatic.
.gk15_rule <- local({
  t15 <- c(
    -0.991455371120812639206854697526329, -0.949107912342758524526189684047851,
    -0.864864423359769072789712788640926, -0.741531185599394439863864773280788,
    -0.586087235467691130294144838258730, -0.405845151377397166906606412076961,
    -0.207784955007898467600689403773245,  0.0,
     0.207784955007898467600689403773245,  0.405845151377397166906606412076961,
     0.586087235467691130294144838258730,  0.741531185599394439863864773280788,
     0.864864423359769072789712788640926,  0.949107912342758524526189684047851,
     0.991455371120812639206854697526329
  )
  wk15 <- c(
    0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
    0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
    0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
    0.204432940075298892414161999234649, 0.209482141084727828012999174891714,
    0.204432940075298892414161999234649, 0.190350578064785409913256402421014,
    0.169004726639267902826583426598550, 0.140653259715525918745189590510238,
    0.104790010322250183839876322541518, 0.063092092629978553290700663189204,
    0.022935322010529224963732008058970
  ) * 0.5
  g7_idx <- c(2L, 4L, 6L, 8L, 10L, 12L, 14L)
  wg7 <- c(
    0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
    0.381830050505118944950369775488975, 0.417959183673469387755102040816327,
    0.381830050505118944950369775488975, 0.279705391489276667901467771423780,
    0.129484966168869693270611432679082
  ) * 0.5
  g7_mask <- rep(FALSE, 15L)
  g7_mask[g7_idx] <- TRUE
  log_wg_full <- rep(-Inf, 15L)
  log_wg_full[g7_idx] <- log(wg7)
  list(nodes = (t15 + 1) * 0.5, log_wk = log(wk15), g7_mask = g7_mask, log_wg = log_wg_full)
})

.ordinate_integrate <- function(log_q, rows, x, scale, lo, hi, control, chart, method = "qCMDE",
                                allow_zero = FALSE, check_spikes = TRUE) {
  forward <- if (chart == "logistic") stats::plogis else atan
  lower_all <- forward((lo - x) / scale)
  width_all <- forward((hi - x) / scale) - lower_all
  log_ws_all <- ifelse(width_all > 0, log(width_all) + log(scale), -Inf)

  eval_panels <- function(idx, panels) {
    m_all <- length(idx)
    grid <- as.numeric(outer(.gk15_rule$nodes, seq_len(panels) - 1L, "+")) / panels
    log_wk <- rep(.gk15_rule$log_wk - log(panels), panels)
    log_wg <- rep(.gk15_rule$log_wg - log(panels), panels)
    is_g7 <- rep(.gk15_rule$g7_mask, panels)
    n_pts <- length(grid)
    lm_f <- rep(NA_real_, m_all)
    err_out <- rep(Inf, m_all)
    peak_x <- rep(NA_real_, m_all)
    max_ld <- rep(-Inf, m_all)
    chunk_size <- 2048L
    for (c_start in seq.int(1L, m_all, by = chunk_size)) {
      c_end <- min(m_all, c_start + chunk_size - 1L)
      c_pos <- seq.int(c_start, c_end)
      c_idx <- idx[c_pos]
      m <- length(c_idx)
      r_sub <- rows[c_idx]
      x_sub <- x[c_idx]
      sc_sub <- scale[c_idx]
      lo_sub <- lower_all[c_idx]
      wd_sub <- width_all[c_idx]
      lws_sub <- log_ws_all[c_idx]
      lo_raw <- lo[c_idx]
      hi_raw <- hi[c_idx]
      clipped_fin <- rep(FALSE, m)
      top_f <- rep(-Inf, m)
      total_f <- numeric(m)
      top_c <- rep(-Inf, m)
      total_c <- numeric(m)
      pk_sub <- rep(NA_real_, m)
      mld_sub <- rep(-Inf, m)
      row_seq <- seq_len(m)
      block <- max(1L, min(n_pts, as.integer(floor(32768 / m))))
      for (first in seq.int(1L, n_pts, by = block)) {
        cells <- seq.int(first, min(n_pts, first + block - 1L))
        u <- lo_sub + outer(wd_sub, grid[cells])
        if (chart == "logistic") {
          point <- x_sub + sc_sub * stats::qlogis(u)
          jacobian <- -log(u) - log1p(-u)
        } else {
          point <- x_sub + sc_sub * tan(u)
          jacobian <- -2 * log(cos(u))
        }
        in_open <- is.finite(point) & (point > lo_raw) & (point < hi_raw)
        if (all(in_open)) {
          log_density <- log_q(rep(r_sub, times = length(cells)), as.numeric(point))
          dim(log_density) <- dim(point)
        } else {
          hit_fin <- (is.finite(lo_raw) & point <= lo_raw) | (is.finite(hi_raw) & point >= hi_raw)
          if (any(hit_fin)) clipped_fin <- clipped_fin | (rowSums(hit_fin) > 0L)
          log_density <- matrix(-Inf, nrow = m, ncol = length(cells))
          if (any(in_open)) {
            row_ids <- rep(r_sub, times = length(cells))
            log_density[in_open] <- log_q(row_ids[in_open], point[in_open])
          }
        }
        base <- log_density + lws_sub + jacobian
        mld_sub <- pmax(mld_sub, log_density[cbind(row_seq, max.col(log_density, ties.method = "first"))])
        terms_f <- sweep(base, 2L, log_wk[cells], "+")
        prev_f <- top_f
        mc_f <- max.col(terms_f, ties.method = "first")
        cand_top <- terms_f[cbind(row_seq, mc_f)]
        upd_pk <- is.finite(cand_top) & cand_top > top_f
        if (any(upd_pk)) {
          pk_sub[upd_pk] <- point[cbind(which(upd_pk), mc_f[upd_pk])]
        }
        top_f <- pmax(top_f, cand_top)
        ok_f <- is.finite(top_f)
        if (any(ok_f)) {
          total_f[ok_f] <- total_f[ok_f] * exp(prev_f[ok_f] - top_f[ok_f]) +
            rowSums(exp(terms_f[ok_f, , drop = FALSE] - top_f[ok_f]))
        }
        g_loc <- which(is_g7[cells])
        if (length(g_loc)) {
          terms_c <- sweep(base[, g_loc, drop = FALSE], 2L, log_wg[cells[g_loc]], "+")
          prev_c <- top_c
          top_c <- pmax(top_c, terms_c[cbind(row_seq, max.col(terms_c, ties.method = "first"))])
          ok_c <- is.finite(top_c)
          if (any(ok_c)) {
            total_c[ok_c] <- total_c[ok_c] * exp(prev_c[ok_c] - top_c[ok_c]) +
              rowSums(exp(terms_c[ok_c, , drop = FALSE] - top_c[ok_c]))
          }
        }
      }
      valid_f <- is.finite(top_f) & is.finite(total_f) & total_f > 0
      valid_c <- is.finite(top_c) & is.finite(total_c) & total_c > 0
      lm_c_sub <- ifelse(valid_f, top_f + log(total_f), if (allow_zero) -Inf else NA_real_)
      lm_g_sub <- ifelse(valid_c, top_c + log(total_c), if (allow_zero) -Inf else NA_real_)
      err_sub <- rep(Inf, m)
      both <- valid_f & valid_c
      if (any(both)) err_sub[both] <- abs(expm1(lm_c_sub[both] - lm_g_sub[both]))
      if (allow_zero) {
        both_zero <- !valid_f & !valid_c
        if (any(both_zero)) err_sub[both_zero] <- 0
        # For sub-domain integrals, only flag single-node dominance when G7 and
        # K15 also disagree noticeably (pure decaying boundary tails naturally
        # concentrate mass on the first node while carrying negligible mass).
        err_sub[valid_f & (1 / total_f) > .25 & (!both | err_sub >= 1e-3)] <- Inf
      } else {
        err_sub[!valid_f | (1 / total_f) > .25] <- Inf
      }
      if (any(clipped_fin)) err_sub[clipped_fin] <- Inf
      lm_f[c_pos] <- lm_c_sub
      err_out[c_pos] <- err_sub
      peak_x[c_pos] <- pk_sub
      max_ld[c_pos] <- mld_sub
    }
    list(log_mass = lm_f, error = err_out, points = n_pts, peak_x = peak_x, max_ld = max_ld)
  }

  target <- 1 - control$normalization_prob
  n_req <- control$normalization_points
  if (!is.null(n_req)) {
    if (target > 0) n_req <- max(n_req, min(1024L, as.integer(ceiling(8 / sqrt(target)))))
    panels <- max(1L, as.integer(ceiling(n_req / 15)))
    res <- eval_panels(seq_along(rows), panels)
    if (!allow_zero && any(!is.finite(res$log_mass))) {
      .ordinate_error("Conditional density cannot be normalized on its support.")
    }
    return(list(log_mass = res$log_mass, error = res$error, points = res$points,
                spike = rep(FALSE, length(rows)), max_ld = res$max_ld))
  }

  is_iwmde <- identical(method, "IWMDE")
  start_panels <- if (is_iwmde) 2L else 4L
  tol_refine <- if (is_iwmde) 1e-4 else 1e-5
  res <- eval_panels(seq_along(rows), start_panels)
  lm <- res$log_mass
  err <- res$error
  points <- res$points
  max_ld <- res$max_ld
  row_panels <- rep(start_panels, length(rows))
  spike <- rep(FALSE, length(rows))
  # Track coarse-grid quadrature discoveries (unreliable error with large mass)
  # so a finer grid that steps over a narrow interior spike cannot silently erase it.
  bad_c0 <- (!is.finite(res$error) | res$error >= 0.025) & is.finite(res$log_mass) & is.finite(res$peak_x)
  best_spike_lm <- ifelse(bad_c0, res$log_mass, -Inf)
  best_spike_x <- ifelse(bad_c0, res$peak_x, NA_real_)
  refine <- which((!allow_zero & !is.finite(lm)) | !is.finite(err) | err >= tol_refine)
  if (length(refine)) {
    prev_lm <- lm[refine]
    mid <- eval_panels(refine, 8L)
    lm[refine] <- mid$log_mass
    err[refine] <- mid$error
    max_ld[refine] <- mid$max_ld
    row_panels[refine] <- 8L
    points <- max(points, mid$points)
    mid_sp <- which((!is.finite(mid$error) | mid$error >= 0.025) &
                      is.finite(mid$log_mass) & is.finite(mid$peak_x))
    if (length(mid_sp)) {
      r_sp <- refine[mid_sp]
      upd_sp <- mid$log_mass[mid_sp] > best_spike_lm[r_sp]
      if (any(upd_sp)) {
        best_spike_lm[r_sp[upd_sp]] <- mid$log_mass[mid_sp[upd_sp]]
        best_spike_x[r_sp[upd_sp]] <- mid$peak_x[mid_sp[upd_sp]]
      }
    }
    jump_mid <- ifelse(is.finite(prev_lm) & is.finite(mid$log_mass),
                       abs(expm1(mid$log_mass - prev_lm)), 0)
    keep2 <- (!allow_zero & !is.finite(mid$log_mass)) | !is.finite(mid$error) |
      mid$error >= tol_refine | jump_mid >= 0.01
    refine2 <- refine[which(keep2)]
    prev_lm2 <- mid$log_mass[which(keep2)]
    if (length(refine2)) {
      n_fine <- 240L
      if (target > 0) n_fine <- max(n_fine, min(1024L, as.integer(ceiling(8 / sqrt(target)))))
      panels_fine <- max(16L, as.integer(ceiling(n_fine / 15)))
      fine <- eval_panels(refine2, panels_fine)
      lm[refine2] <- fine$log_mass
      err[refine2] <- fine$error
      max_ld[refine2] <- fine$max_ld
      row_panels[refine2] <- panels_fine
      points <- max(points, fine$points)
      fine_sp <- which((!is.finite(fine$error) | fine$error >= 0.025) &
                         is.finite(fine$log_mass) & is.finite(fine$peak_x))
      if (length(fine_sp)) {
        r_sp <- refine2[fine_sp]
        upd_sp <- fine$log_mass[fine_sp] > best_spike_lm[r_sp]
        if (any(upd_sp)) {
          best_spike_lm[r_sp[upd_sp]] <- fine$log_mass[fine_sp[upd_sp]]
          best_spike_x[r_sp[upd_sp]] <- fine$peak_x[fine_sp[upd_sp]]
        }
      }
      # If refinement uncovered materially different mass than the coarser grid,
      # confirm with a doubled panel count so a newly discovered mode is resolved.
      jump_fine <- ifelse(is.finite(prev_lm2) & is.finite(fine$log_mass),
                          abs(expm1(fine$log_mass - prev_lm2)), 0)
      verify <- which(is.finite(fine$error) & fine$error < 0.025 & jump_fine >= 0.01)
      if (length(verify)) {
        v_idx <- refine2[verify]
        panels_finer <- min(256L, 2L * panels_fine)
        finer <- eval_panels(v_idx, panels_finer)
        disagree <- ifelse(is.finite(finer$log_mass) & is.finite(fine$log_mass[verify]),
                           abs(expm1(finer$log_mass - fine$log_mass[verify])), Inf)
        lm[v_idx] <- finer$log_mass
        err[v_idx] <- pmax(finer$error, disagree)
        max_ld[v_idx] <- finer$max_ld
        row_panels[v_idx] <- panels_finer
        points <- max(points, finer$points)
        finer_sp <- which((!is.finite(err[v_idx]) | err[v_idx] >= 0.025) &
                            is.finite(finer$log_mass) & is.finite(finer$peak_x))
        if (length(finer_sp)) {
          r_sp <- v_idx[finer_sp]
          upd_sp <- finer$log_mass[finer_sp] > best_spike_lm[r_sp]
          if (any(upd_sp)) {
            best_spike_lm[r_sp[upd_sp]] <- finer$log_mass[finer_sp[upd_sp]]
            best_spike_x[r_sp[upd_sp]] <- finer$peak_x[finer_sp[upd_sp]]
          }
        }
      }
    }
    # If an earlier or final pass hit an unreliable error at a dominant coordinate
    # (either still unreliable, or superseded by a lower-mass fine grid), test
    # whether that coordinate is a genuine sharp interior spike narrower than the
    # final grid spacing; if so, resolve via a 3-piece zoom or flag spike = TRUE
    # so subsequent retries cannot silently erase the discovery.
    if (check_spikes) {
      chk_sp <- which(is.finite(best_spike_lm) & is.finite(best_spike_x) &
                        ((!is.finite(err) | err >= 0.025) |
                           (is.finite(lm) & best_spike_lm > lm + 0.01)))
      if (length(chk_sp)) {
        z_sp <- best_spike_x[chk_sp]
        lo_s <- lo[chk_sp]
        hi_s <- hi[chk_sp]
        if (chart == "logistic") {
          u_sp <- stats::plogis((z_sp - x[chk_sp]) / scale[chk_sp])
          h_sp <- scale[chk_sp] * width_all[chk_sp] /
            (15 * row_panels[chk_sp] * pmax(1e-12, u_sp * (1 - u_sp)))
        } else {
          t_sp <- (z_sp - x[chk_sp]) / scale[chk_sp]
          h_sp <- scale[chk_sp] * (1 + t_sp * t_sp) * width_all[chk_sp] /
            (15 * row_panels[chk_sp])
        }
        h_left <- ifelse(is.finite(lo_s), pmin(h_sp, 0.5 * (z_sp - lo_s)), h_sp)
        h_right <- ifelse(is.finite(hi_s), pmin(h_sp, 0.5 * (hi_s - z_sp)), h_sp)
        zl <- z_sp - h_left
        zr <- z_sp + h_right
        ok_sp <- is.finite(h_left) & is.finite(h_right) &
          zl > lo_s & zl < z_sp & zr > z_sp & zr < hi_s
        if (any(ok_sp)) {
          i_sp <- chk_sp[ok_sp]
          z0 <- z_sp[ok_sp]
          f0 <- log_q(rows[i_sp], z0)
          fl <- log_q(rows[i_sp], zl[ok_sp])
          fr <- log_q(rows[i_sp], zr[ok_sp])
          is_sp <- is.finite(f0) & !is.na(fl) & !is.na(fr) & ((f0 - pmax(fl, fr)) > 1.5)
          if (any(is_sp)) {
            hit_i <- i_sp[is_sp]
            z_h <- z0[is_sp]
            h_h <- h_sp[ok_sp][is_sp]
            dx_h <- abs(z_h - x[hit_i])
            rad_h <- ifelse(is.finite(dx_h) & dx_h > 2 * scale[hit_i], pmin(2 * h_h, 0.5 * dx_h), 2 * h_h)
            lo_h <- lo[hit_i]
            hi_h <- hi[hit_i]
            a_h <- pmax(lo_h, z_h - rad_h)
            b_h <- pmin(hi_h, z_h + rad_h)
            sc_m <- pmax(1e-12 * scale[hit_i], 0.125 * (b_h - a_h))
            rm_3 <- .ordinate_integrate(
              log_q, rows[hit_i], z_h, sc_m, a_h, b_h, control, chart,
              method = method, allow_zero = TRUE, check_spikes = FALSE
            )
            points <- max(points, rm_3$points)
            m_h <- length(hit_i)
            lm_l <- rep(-Inf, m_h); err_l <- numeric(m_h)
            lm_u <- rep(-Inf, m_h); err_u <- numeric(m_h)
            has_l <- which(a_h > lo_h)
            if (length(has_l)) {
              c_l <- ifelse(is.finite(lo_h[has_l]), 0.5 * (lo_h[has_l] + a_h[has_l]),
                            pmin(x[hit_i[has_l]], a_h[has_l] - scale[hit_i[has_l]]))
              rl_3 <- .ordinate_integrate(
                log_q, rows[hit_i[has_l]], c_l, scale[hit_i[has_l]],
                lo_h[has_l], a_h[has_l], control, chart,
                method = method, allow_zero = TRUE, check_spikes = FALSE
              )
              points <- max(points, rl_3$points)
              lm_l[has_l] <- rl_3$log_mass
              err_l[has_l] <- rl_3$error
            }
            has_u <- which(b_h < hi_h)
            if (length(has_u)) {
              c_u <- ifelse(is.finite(hi_h[has_u]), 0.5 * (b_h[has_u] + hi_h[has_u]),
                            pmax(x[hit_i[has_u]], b_h[has_u] + scale[hit_i[has_u]]))
              ru_3 <- .ordinate_integrate(
                log_q, rows[hit_i[has_u]], c_u, scale[hit_i[has_u]],
                b_h[has_u], hi_h[has_u], control, chart,
                method = method, allow_zero = TRUE, check_spikes = FALSE
              )
              points <- max(points, ru_3$points)
              lm_u[has_u] <- ru_3$log_mass
              err_u[has_u] <- ru_3$error
            }
            lm_m <- rm_3$log_mass
            err_m <- rm_3$error
            m_top <- pmax(lm_l, lm_m, lm_u)
            ok_top <- is.finite(m_top)
            w_l <- ifelse(ok_top & is.finite(lm_l), exp(lm_l - m_top), 0)
            w_m <- ifelse(ok_top & is.finite(lm_m), exp(lm_m - m_top), 0)
            w_u <- ifelse(ok_top & is.finite(lm_u), exp(lm_u - m_top), 0)
            w_tot <- w_l + w_m + w_u
            lm_3 <- ifelse(ok_top & w_tot > 0, m_top + log(w_tot), NA_real_)
            err_3 <- rep(Inf, m_h)
            ok_c <- is.finite(lm_3)
            if (any(ok_c)) {
              wt_c <- w_tot[ok_c]
              wl_c <- w_l[ok_c]; wm_c <- w_m[ok_c]; wu_c <- w_u[ok_c]
              c_l_e <- ifelse(wl_c > 1e-12 * wt_c, wl_c * err_l[ok_c], wl_c)
              c_m_e <- ifelse(wm_c > 1e-12 * wt_c, wm_c * err_m[ok_c], wm_c)
              c_u_e <- ifelse(wu_c > 1e-12 * wt_c, wu_c * err_u[ok_c], wu_c)
              bb_l <- ifelse(wl_c >= 0.01 * wt_c & (!is.finite(err_l[ok_c]) | err_l[ok_c] >= 0.05), err_l[ok_c], 0)
              bb_m <- ifelse(wm_c >= 0.01 * wt_c & (!is.finite(err_m[ok_c]) | err_m[ok_c] >= 0.05), err_m[ok_c], 0)
              bb_u <- ifelse(wu_c >= 0.01 * wt_c & (!is.finite(err_u[ok_c]) | err_u[ok_c] >= 0.05), err_u[ok_c], 0)
              err_3[ok_c] <- pmax((c_l_e + c_m_e + c_u_e) / wt_c, bb_l, bb_m, bb_u)
            }
            ok_lm3 <- (!is.finite(err[hit_i]) | err[hit_i] >= 0.025) | (lm_3 >= lm[hit_i] - 1e-4)
            resolved_3 <- is.finite(lm_3) & is.finite(err_3) & err_3 < 0.025 &
              ok_lm3 & is.finite(rm_3$max_ld) & (rm_3$max_ld >= f0[is_sp] - 1.5)
            if (any(resolved_3)) {
              lm[hit_i[resolved_3]] <- lm_3[resolved_3]
              err[hit_i[resolved_3]] <- err_3[resolved_3]
            }
            if (any(!resolved_3)) {
              err[hit_i[!resolved_3]] <- Inf
              spike[hit_i[!resolved_3]] <- TRUE
            }
          }
        }
      }
    }
  }
  if (!allow_zero && any(!is.finite(lm))) {
    .ordinate_error("Conditional density cannot be normalized on its support.")
  }
  list(log_mass = lm, error = err, points = points, spike = spike, max_ld = max_ld)
}

.ordinate_precision <- function(x, chain, expected) {
  average <- mean(x)
  if (average <= 0 || length(x) < 4L || !all(expected %in% chain)) {
    return(c(relative = NA_real_, ess = NA_real_, batch_var = NA_real_, between_var = NA_real_))
  }
  by_chain <- split(x, chain)
  size <- max(2L, floor(sqrt(min(lengths(by_chain)))))
  count <- floor(lengths(by_chain) / size)
  if (any(count < 2)) {
    return(c(relative = NA_real_, ess = NA_real_, batch_var = NA_real_, between_var = NA_real_))
  }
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
  c(relative = mcse / average, ess = effective, batch_var = batch_variance, between_var = between)
}

