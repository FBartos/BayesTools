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
      # Detect separated concentrations (recursive local-scale gaps > 0.5 * local SD)
      # and sharp embedded spikes (dense >= 2% or >= 5% window far narrower than local SD)
      # so multi-scale and narrow-in-wide multimodal densities integrate every mode
      # on its own local scale.
      cluster_cuts <- numeric(0)
      if (length(x_pool) >= 6L) {
        xs <- sort(x_pool)
        n_xs <- length(xs)
        min_side <- max(3L, as.integer(floor(0.005 * n_xs)))
        segs <- list(list(i1 = 1L, i2 = n_xs, lo = -Inf, hi = Inf))
        cuts_acc <- numeric(0)
        for (depth in 1:4) {
          next_segs <- list()
          split_any <- FALSE
          for (sg in segs) {
            i1 <- sg$i1
            i2 <- sg$i2
            m_sg <- i2 - i1 + 1L
            if (m_sg < 4L || length(cuts_acc) >= 14L) {
              next_segs[[length(next_segs) + 1L]] <- sg
              next
            }
            x_sg <- xs[i1:i2]
            sd_sg <- stats::sd(x_sg)
            if (!is.finite(sd_sg) || sd_sg <= 0) {
              next_segs[[length(next_segs) + 1L]] <- sg
              next
            }
            kept <- integer(0)
            if (m_sg >= 2L * min_side) {
              gaps <- diff(x_sg)
              cand_g <- which(gaps > 0.5 * sd_sg)
              prev_end <- 0L
              for (g in cand_g) {
                if ((g - prev_end) >= min_side && (m_sg - g) >= min_side) {
                  kept <- c(kept, g)
                  prev_end <- g
                  if (length(cuts_acc) + length(kept) >= 14L) break
                }
              }
            }
            if (length(kept)) {
              split_any <- TRUE
              cut_pts <- 0.5 * (x_sg[kept] + x_sg[kept + 1L])
              cuts_acc <- c(cuts_acc, cut_pts)
              starts <- c(1L, kept + 1L)
              ends <- c(kept, m_sg)
              b_edges <- c(sg$lo, cut_pts, sg$hi)
              for (k in seq_along(starts)) {
                next_segs[[length(next_segs) + 1L]] <- list(
                  i1 = i1 + starts[k] - 1L, i2 = i1 + ends[k] - 1L,
                  lo = b_edges[k], hi = b_edges[k + 1L]
                )
              }
              next
            }
            if (length(cuts_acc) <= 12L) {
              w_cands <- unique(c(
                max(8L, as.integer(floor(0.05 * m_sg))),
                max(5L, as.integer(floor(0.025 * m_sg))),
                max(4L, as.integer(floor(0.015 * m_sg))),
                3L
              ))
              spike_split <- FALSE
              for (w_sp in w_cands) {
                if (m_sg < w_sp + 1L) next
                spans <- x_sg[w_sp:m_sg] - x_sg[1L:(m_sg - w_sp + 1L)]
                sp_thresh <- min(0.06, 1.5 * (w_sp / m_sg)) * sd_sg
                cand_idx <- which(is.finite(spans) & spans > 0 & spans < sp_thresh)
                if (!length(cand_idx)) next
                cand_idx <- cand_idx[order(spans[cand_idx])]
                tested_lo <- integer(0)
                tested_hi <- integer(0)
                n_checked <- 0L
                for (k_min in cand_idx) {
                  if (n_checked >= 32L) break
                  if (length(tested_lo) && any(k_min <= tested_hi & (k_min + w_sp - 1L) >= tested_lo)) next
                  sp_min <- spans[k_min]
                  core_lo <- k_min
                  core_hi <- k_min + w_sp - 1L
                  step_ref <- max(sp_min / max(1L, w_sp - 1L), 1e-12 * sd_sg)
                  while (core_lo > 1L && (x_sg[core_lo] - x_sg[core_lo - 1L]) <= 12 * step_ref) {
                    core_lo <- core_lo - 1L
                  }
                  while (core_hi < m_sg && (x_sg[core_hi + 1L] - x_sg[core_hi]) <= 12 * step_ref) {
                    core_hi <- core_hi + 1L
                  }
                  sp_sd <- stats::sd(x_sg[core_lo:core_hi])
                  # If neighbor expansion pulled in broad-component draws and inflated
                  # core SD past the threshold, keep the unexpanded tight window.
                  if (!is.finite(sp_sd) || sp_sd >= 0.05 * sd_sg) {
                    core_lo <- k_min
                    core_hi <- k_min + w_sp - 1L
                    sp_sd <- stats::sd(x_sg[core_lo:core_hi])
                  }
                  tested_lo <- c(tested_lo, core_lo)
                  tested_hi <- c(tested_hi, core_hi)
                  n_checked <- n_checked + 1L
                  sp_med <- stats::median(x_sg[core_lo:core_hi])
                  if (!is.finite(sp_sd) || sp_sd <= 0 || sp_sd >= 0.05 * sd_sg) next
                  # Verify genuine local sharpness inside this segment. Interior
                  # candidates check outward scales up to 0.25*sd_sg so small-sample
                  # SD underestimates still clear narrow spikes; one-sided outer-
                  # boundary candidates check only 5*sp_sd so slow integrable
                  # boundary power laws (e.g. Gamma(shape < 1)) are not over-split.
                  r_in <- r[x[r] >= x_sg[core_lo] & x[r] <= x_sg[core_hi]]
                  r_pr <- if (length(r_in)) r_in[seq_len(min(5L, length(r_in)))] else r[seq_len(min(5L, length(r)))]
                  np <- length(r_pr)
                  z0 <- rep(sp_med, np)
                  h0 <- kernel(r_pr, z0)
                  int_l <- is.finite(sg$lo) & sg$lo > lower[r_pr]
                  int_r <- is.finite(sg$hi) & sg$hi < upper[r_pr]
                  d_cap <- 0.25 * sd_sg
                  one_sided_outer <- any((!int_l & (sp_med - 5 * sp_sd) < lower[r_pr]) |
                                         (!int_r & (sp_med + 5 * sp_sd) > upper[r_pr]))
                  d_probes <- if (one_sided_outer) {
                    min(5 * sp_sd, d_cap)
                  } else {
                    unique(c(
                      min(5 * sp_sd, d_cap),
                      min(15 * sp_sd, d_cap),
                      min(45 * sp_sd, d_cap),
                      d_cap
                    ))
                  }
                  d_hit <- NA_real_
                  for (d_p in d_probes) {
                    zl_raw <- ifelse(int_l, pmax(sg$lo, sp_med - d_p), sp_med - d_p)
                    zr_raw <- ifelse(int_r, pmin(sg$hi, sp_med + d_p), sp_med + d_p)
                    in_l <- ifelse(int_l, zl_raw < sp_med, zl_raw >= lower[r_pr])
                    in_r <- ifelse(int_r, zr_raw > sp_med, zr_raw <= upper[r_pr])
                    if (!any(in_l | in_r)) next
                    hl <- ifelse(in_l, kernel(r_pr, pmax(lower[r_pr], zl_raw)), NA_real_)
                    hr <- ifelse(in_r, kernel(r_pr, pmin(upper[r_pr], zr_raw)), NA_real_)
                    drop_l <- ifelse(in_l & is.finite(h0) & is.finite(hl), h0 - hl, NA_real_)
                    drop_r <- ifelse(in_r & is.finite(h0) & is.finite(hr), h0 - hr, NA_real_)
                    drop_val <- ifelse(in_l & in_r, pmin(drop_l, drop_r), ifelse(in_l, drop_l, drop_r))
                    med_drop <- stats::median(drop_val, na.rm = TRUE)
                    if (is.finite(med_drop) && med_drop > 1.5) {
                      d_hit <- d_p
                      break
                    }
                  }
                  if (!is.finite(d_hit)) next
                  core_span <- x_sg[core_hi] - x_sg[core_lo]
                  pad_base <- max(10 * sp_sd, 0.75 * core_span)
                  pad <- if (d_hit < d_cap) {
                    max(pad_base, min(1.5 * d_hit, d_cap))
                  } else {
                    max(pad_base, min(30 * sp_sd, 0.1 * sd_sg))
                  }
                  c_lo <- sp_med - pad
                  c_hi <- sp_med + pad
                  min_lo <- min(lower[r])
                  max_hi <- max(upper[r])
                  local_cuts <- numeric(0)
                  if (c_lo > min_lo && c_lo > sg$lo) local_cuts <- c(local_cuts, c_lo)
                  if (c_hi < max_hi && c_hi < sg$hi) local_cuts <- c(local_cuts, c_hi)
                  if (length(local_cuts)) {
                    cuts_acc <- c(cuts_acc, local_cuts)
                    split_any <- TRUE
                    spike_split <- TRUE
                    b_edges <- c(sg$lo, local_cuts, sg$hi)
                    for (k in seq_len(length(b_edges) - 1L)) {
                      in_k <- which(x_sg >= b_edges[k] & (if (k < length(b_edges) - 1L) x_sg < b_edges[k + 1L] else x_sg <= b_edges[k + 1L]))
                      if (length(in_k)) {
                        next_segs[[length(next_segs) + 1L]] <- list(
                          i1 = i1 + in_k[1L] - 1L, i2 = i1 + in_k[length(in_k)] - 1L,
                          lo = b_edges[k], hi = b_edges[k + 1L]
                        )
                      }
                    }
                    break
                  }
                }
                if (spike_split) break
              }
              if (spike_split) next
            }
            next_segs[[length(next_segs) + 1L]] <- sg
          }
          segs <- next_segs
          if (!split_any) break
        }
        if (length(cuts_acc)) {
          cluster_cuts <- sort(unique(cuts_acc))
          # Isolate any narrow concentration sitting inside a much wider finite sub-interval
          # (e.g. a majority sharp spike enclosed by broad-tail gap cuts).
          edges0 <- c(-Inf, cluster_cuts, Inf)
          extra_cuts <- numeric(0)
          for (cl in seq_len(length(edges0) - 1L)) {
            a_cl <- edges0[cl]
            b_cl <- edges0[cl + 1L]
            if (!is.finite(a_cl) || !is.finite(b_cl)) next
            x_cl <- x_pool[x_pool >= a_cl & x_pool <= b_cl]
            if (length(x_cl) < 5L) next
            mad_cl <- stats::mad(x_cl)
            if (is.finite(mad_cl) && mad_cl > 0 && (b_cl - a_cl) > 25 * mad_cl) {
              med_cl <- stats::median(x_cl)
              pad_cl <- 10 * mad_cl
              if (med_cl - pad_cl > a_cl) extra_cuts <- c(extra_cuts, med_cl - pad_cl)
              if (med_cl + pad_cl < b_cl) extra_cuts <- c(extra_cuts, med_cl + pad_cl)
            }
          }
          if (length(extra_cuts)) cluster_cuts <- sort(unique(c(cluster_cuts, extra_cuts)))
        }
      }
      if (length(cluster_cuts)) {
        m_r <- length(r)
        edges <- c(-Inf, cluster_cuts, Inf)
        n_cl <- length(edges) - 1L
        lm_parts <- matrix(-Inf, m_r, n_cl)
        err_parts <- matrix(0, m_r, n_cl)
        for (cl in seq_len(n_cl)) {
          lo_cl <- pmax(lower[r], edges[cl])
          hi_cl <- pmin(upper[r], edges[cl + 1L])
          ok_cl <- which(hi_cl > lo_cl)
          if (!length(ok_cl)) next
          x_cl <- x_pool[x_pool >= edges[cl] & x_pool <= edges[cl + 1L]]
          if (length(x_cl)) {
            c_cl <- stats::median(x_cl)
            sd_cl <- stats::sd(x_cl)
            s_cl <- if (is.finite(sd_cl) && sd_cl > 0) max(1e-8 * scale, sd_cl) else scale
          } else {
            c_cl <- if (is.finite(edges[cl]) && is.finite(edges[cl + 1L])) {
              0.5 * (edges[cl] + edges[cl + 1L])
            } else if (is.finite(edges[cl])) {
              edges[cl]
            } else if (is.finite(edges[cl + 1L])) {
              edges[cl + 1L]
            } else {
              stats::median(x_pool)
            }
            s_cl <- scale
          }
          res_cl <- .ordinate_integrate(
            kernel, r[ok_cl], rep(c_cl, length(ok_cl)), rep(s_cl, length(ok_cl)),
            lo_cl[ok_cl], hi_cl[ok_cl], control, normalization_chart,
            method = method, allow_zero = TRUE
          )
          lm_parts[ok_cl, cl] <- res_cl$log_mass
          err_parts[ok_cl, cl] <- res_cl$error
          points <- max(points, res_cl$points)
        }
        m_top <- apply(lm_parts, 1L, max)
        ok_top <- is.finite(m_top)
        w_mat <- matrix(0, m_r, n_cl)
        if (any(ok_top)) {
          fin_p <- is.finite(lm_parts) & ok_top
          w_mat[fin_p] <- exp(lm_parts[fin_p] - m_top[row(lm_parts)[fin_p]])
        }
        w_tot <- rowSums(w_mat)
        lm_r <- ifelse(ok_top & w_tot > 0, m_top + log(w_tot), NA_real_)
        err_r <- rep(Inf, m_r)
        ok_c <- is.finite(lm_r)
        if (any(ok_c)) {
          wt_c <- w_tot[ok_c]
          wm_c <- w_mat[ok_c, , drop = FALSE]
          em_c <- err_parts[ok_c, , drop = FALSE]
          # Only propagate Inf from pieces carrying > 1e-12 share of total mass.
          err_c <- ifelse(wm_c > 1e-12 * wt_c, wm_c * em_c, wm_c)
          err_r[ok_c] <- rowSums(err_c) / wt_c
        }
        if (any(!is.finite(lm_r))) {
          # Fall back to standard global pass for any row that saw zero mass across clusters.
          miss <- which(!is.finite(lm_r))
          fb <- .ordinate_integrate(kernel, r[miss], x[r[miss]], rep(scale, length(miss)),
                                    lower[r[miss]], upper[r[miss]], control, normalization_chart, method = method)
          lm_r[miss] <- fb$log_mass
          err_r[miss] <- fb$error
          points <- max(points, fb$points)
        }
      } else {
        normalized <- .ordinate_integrate(kernel, r, x[r], rep(scale, length(r)), lower[r], upper[r], control, normalization_chart, method = method)
        lm_r <- normalized$log_mass
        err_r <- normalized$error
        points <- max(points, normalized$points)
      }
      # Tail draws far from the marginal bulk or near a sharp conditional peak
      # (e.g. tau | retained random effects near 0) can compress the peak into a
      # tiny fraction of the tangent/logistic chart; adaptively retry only flagged
      # rows while never shrinking the global chart alone (which can drop a
      # distant mode on a multimodal conditional density).
      bad <- which(!is.finite(err_r) | err_r >= 0.025)
      if (length(bad)) {
        med <- stats::median(x_pool)
        init_res <- is.finite(lm_r) & is.finite(err_r) & err_r < 0.25
        max_lm <- ifelse(init_res, lm_r, -Inf)
        max_lm_err <- ifelse(init_res, err_r, Inf)
        if (length(cluster_cuts) && exists("lm_parts", inherits = FALSE)) {
          # Even if one minor cluster piece failed, the sum of already-resolved pieces
          # is a valid lower bound on the total mass so a global retry cannot drop modes.
          ok_piece <- is.finite(lm_parts) & is.finite(err_parts) & err_parts < 0.25
          has_ok <- rowSums(ok_piece) > 0L
          if (any(has_ok)) {
            lm_ok <- ifelse(ok_piece, lm_parts, -Inf)
            top_ok <- apply(lm_ok, 1L, max)
            w_ok <- matrix(0, nrow(lm_parts), ncol(lm_parts))
            fin_ok <- ok_piece & is.finite(top_ok)
            w_ok[fin_ok] <- exp(lm_ok[fin_ok] - top_ok[row(lm_ok)[fin_ok]])
            wt_ok <- rowSums(w_ok)
            lb_lm <- ifelse(has_ok & is.finite(top_ok) & wt_ok > 0, top_ok + log(wt_ok), -Inf)
            lb_err <- ifelse(has_ok & wt_ok > 0, rowSums(w_ok * ifelse(ok_piece, err_parts, 0)) / wt_ok, Inf)
            use_lb <- is.finite(lb_lm) & (!is.finite(max_lm) | lb_lm > max_lm)
            if (any(use_lb)) {
              max_lm[use_lb] <- lb_lm[use_lb]
              max_lm_err[use_lb] <- lb_err[use_lb]
            }
          }
        }
        update_best <- function(idx, cand_lm, cand_err) {
          fin_cand <- is.finite(cand_lm)
          if (!any(fin_cand)) return(invisible(NULL))
          # Track the largest mass seen by a reasonably resolved chart together
          # with its own error bound, so a coarse overestimate cannot veto a
          # tighter retry while a drop exceeding combined bounds is flagged.
          seen_hi <- max_lm[idx]
          seen_err <- max_lm_err[idx]
          cand_e_fin <- ifelse(is.finite(cand_err), cand_err, 0)
          tol_drop <- pmax(1e-3, 1.5 * (seen_err + cand_e_fin))
          mass_drop <- fin_cand & is.finite(seen_hi) & (cand_lm < seen_hi - tol_drop)
          eff_err <- cand_err
          if (any(mass_drop)) {
            eff_err[mass_drop] <- pmax(eff_err[mass_drop], abs(expm1(seen_hi[mass_drop] - cand_lm[mass_drop])))
          }
          resolved_cand <- fin_cand & is.finite(cand_err) & cand_err < 0.25
          better <- fin_cand & !mass_drop &
            ((!is.finite(err_r[idx]) & is.finite(eff_err)) | (eff_err < err_r[idx]))
          if (any(better)) {
            lm_r[idx[better]] <<- cand_lm[better]
            err_r[idx[better]] <<- eff_err[better]
          }
          # Update resolved-mass tracker: adopt higher resolved mass, or tighten
          # the reference when a lower-error candidate beats it within tolerance.
          upd_hi <- resolved_cand & (!is.finite(seen_hi) | cand_lm > seen_hi |
                                       (better & cand_err < seen_err))
          if (any(upd_hi)) {
            max_lm[idx[upd_hi]] <<- cand_lm[upd_hi]
            max_lm_err[idx[upd_hi]] <<- cand_err[upd_hi]
          }
          # If a newly resolved chart uncovers strictly more mass than the current
          # estimate beyond combined error bounds, reflect that discrepancy.
          cur_tol <- pmax(1e-3, 1.5 * (ifelse(is.finite(err_r[idx]), err_r[idx], 0) + cand_e_fin))
          mass_gain <- resolved_cand & is.finite(lm_r[idx]) & (cand_lm > lm_r[idx] + cur_tol) & !better
          if (any(mass_gain)) {
            disc <- abs(expm1(cand_lm[mass_gain] - lm_r[idx[mass_gain]]))
            err_r[idx[mass_gain]] <<- pmax(err_r[idx[mass_gain]], disc)
          }
          invisible(NULL)
        }
        retry_one <- function(idx, center_vec, scale_vec, ctrl) {
          res <- tryCatch(
            .ordinate_integrate(kernel, r[idx], center_vec, scale_vec,
                                lower[r[idx]], upper[r[idx]], ctrl, normalization_chart, method = method),
            error = function(e) NULL
          )
          if (is.null(res)) return(invisible(NULL))
          points <<- max(points, res$points)
          update_best(idx, res$log_mass, res$error)
        }
        wide_sc <- pmax(scale, abs(x[r[bad]] - med))
        if (any(wide_sc > scale)) retry_one(bad, x[r[bad]], wide_sc, control)
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) retry_one(bad, rep(med, length(bad)), rep(scale, length(bad)), control)
        # If a material share of draws failed the initial pass, also cross-check
        # the remaining draws at the stratum median so remote draws cannot
        # silently step over a narrow spike concentrated near the bulk.
        if (length(bad) >= max(5L, as.integer(ceiling(0.05 * length(r))))) {
          other <- setdiff(seq_along(r), bad)
          if (length(other)) {
            retry_one(other, rep(med, length(other)), rep(scale, length(other)), control)
          }
        }
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) {
          # Estimate local conditional scale from 3-point curvature and distance
          # to any finite support boundary, then integrate via an exact 3-piece
          # domain split [lo, a] U [a, b] U [b, hi] around the local peak so the
          # local peak resolves cleanly WITHOUT compressing distant modes.
          rb <- r[bad]
          xb <- x[rb]
          lob <- lower[rb]
          hib <- upper[rb]
          d_bound <- pmin(xb - lob, hib - xb)
          h <- pmin(0.05 * scale, ifelse(is.finite(d_bound) & d_bound > 0, 0.25 * d_bound, 0.05 * scale))
          loc_sc <- ifelse(is.finite(d_bound) & d_bound > 0 & d_bound < 0.1 * scale, 0.25 * d_bound, scale)
          has_curv <- rep(FALSE, length(bad))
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
              if (any(use_c)) {
                loc_sc[idx_h[use_c]] <- 1 / sqrt(curv[use_c])
                has_curv[idx_h[use_c]] <- TRUE
              }
            }
          }
          loc_sc <- pmax(1e-8 * scale, pmin(scale, loc_sc))
          has_local <- (has_curv & loc_sc < 0.5 * scale) |
            (is.finite(d_bound) & d_bound > 0 & d_bound < 0.1 * scale)
          rad <- 12 * loc_sc
          a_cut <- pmax(lob, xb - rad)
          b_cut <- pmin(hib, xb + rad)
          split_integrate <- function(idx_local, ctrl_use) {
            m_b <- length(idx_local)
            r_b <- r[idx_local]
            x_b <- x[r_b]
            lo_b <- lower[r_b]
            hi_b <- upper[r_b]
            sc_b <- loc_sc[match(idx_local, bad)]
            a_b <- a_cut[match(idx_local, bad)]
            b_b <- b_cut[match(idx_local, bad)]
            res_m <- tryCatch(
              .ordinate_integrate(kernel, r_b, x_b, sc_b, a_b, b_b, ctrl_use,
                                  normalization_chart, method = method, allow_zero = TRUE),
              error = function(e) NULL
            )
            if (is.null(res_m)) return(invisible(NULL))
            points <<- max(points, res_m$points)
            lm_l <- rep(-Inf, m_b); err_l <- numeric(m_b)
            lm_u <- rep(-Inf, m_b); err_u <- numeric(m_b)
            has_l <- which(a_b > lo_b)
            if (length(has_l)) {
              c_l <- numeric(length(has_l))
              s_l <- numeric(length(has_l))
              for (k in seq_along(has_l)) {
                ii <- has_l[k]
                xl <- x_pool[x_pool > lo_b[ii] & x_pool < a_b[ii]]
                if (length(xl) >= 2L) {
                  c_l[k] <- stats::median(xl)
                  sd_l <- stats::sd(xl)
                  s_l[k] <- if (is.finite(sd_l) && sd_l > 0) max(sc_b[ii], min(scale, sd_l)) else scale
                } else if (length(xl) == 1L) {
                  c_l[k] <- xl[1L]
                  s_l[k] <- max(sc_b[ii], 0.25 * scale)
                } else {
                  c_l[k] <- if (is.finite(lo_b[ii])) 0.5 * (lo_b[ii] + a_b[ii]) else min(a_b[ii] - scale, med)
                  s_l[k] <- scale
                }
              }
              res_l <- tryCatch(
                .ordinate_integrate(kernel, r_b[has_l], c_l, s_l, lo_b[has_l], a_b[has_l], ctrl_use,
                                    normalization_chart, method = method, allow_zero = TRUE),
                error = function(e) NULL
              )
              if (is.null(res_l)) return(invisible(NULL))
              points <<- max(points, res_l$points)
              lm_l[has_l] <- res_l$log_mass
              err_l[has_l] <- res_l$error
            }
            has_u <- which(b_b < hi_b)
            if (length(has_u)) {
              c_u <- numeric(length(has_u))
              s_u <- numeric(length(has_u))
              for (k in seq_along(has_u)) {
                ii <- has_u[k]
                xu <- x_pool[x_pool > b_b[ii] & x_pool < hi_b[ii]]
                if (length(xu) >= 2L) {
                  c_u[k] <- stats::median(xu)
                  sd_u <- stats::sd(xu)
                  s_u[k] <- if (is.finite(sd_u) && sd_u > 0) max(sc_b[ii], min(scale, sd_u)) else scale
                } else if (length(xu) == 1L) {
                  c_u[k] <- xu[1L]
                  s_u[k] <- max(sc_b[ii], 0.25 * scale)
                } else {
                  c_u[k] <- if (is.finite(hi_b[ii])) 0.5 * (b_b[ii] + hi_b[ii]) else max(b_b[ii] + scale, med)
                  s_u[k] <- scale
                }
              }
              res_u <- tryCatch(
                .ordinate_integrate(kernel, r_b[has_u], c_u, s_u, b_b[has_u], hi_b[has_u], ctrl_use,
                                    normalization_chart, method = method, allow_zero = TRUE),
                error = function(e) NULL
              )
              if (is.null(res_u)) return(invisible(NULL))
              points <<- max(points, res_u$points)
              lm_u[has_u] <- res_u$log_mass
              err_u[has_u] <- res_u$error
            }
            lm_m <- res_m$log_mass
            err_m <- res_m$error
            m_top <- pmax(lm_l, lm_m, lm_u)
            ok_top <- is.finite(m_top)
            w_l <- ifelse(ok_top & is.finite(lm_l), exp(lm_l - m_top), 0)
            w_m <- ifelse(ok_top & is.finite(lm_m), exp(lm_m - m_top), 0)
            w_u <- ifelse(ok_top & is.finite(lm_u), exp(lm_u - m_top), 0)
            w_tot <- w_l + w_m + w_u
            lm_comb <- ifelse(ok_top & w_tot > 0, m_top + log(w_tot), NA_real_)
            err_comb <- rep(Inf, m_b)
            ok_c <- is.finite(lm_comb)
            if (any(ok_c)) {
              wt_c <- w_tot[ok_c]
              wl_c <- w_l[ok_c]; wm_c <- w_m[ok_c]; wu_c <- w_u[ok_c]
              c_l_e <- ifelse(wl_c > 1e-12 * wt_c, wl_c * err_l[ok_c], wl_c)
              c_m_e <- ifelse(wm_c > 1e-12 * wt_c, wm_c * err_m[ok_c], wm_c)
              c_u_e <- ifelse(wu_c > 1e-12 * wt_c, wu_c * err_u[ok_c], wu_c)
              err_comb[ok_c] <- (c_l_e + c_m_e + c_u_e) / wt_c
            }
            update_best(idx_local, lm_comb, err_comb)
          }
          bad_local <- bad[has_local]
          if (length(bad_local)) split_integrate(bad_local, control)
          bad2 <- which(!is.finite(err_r) | err_r >= 0.025)
          if (length(bad2)) {
            ctrl_fine <- control
            ctrl_fine$normalization_points <- min(2048L, max(512L, 2L * as.integer(points)))
            xb2 <- x[r[bad2]]
            sc2 <- pmax(scale, abs(xb2 - med))
            retry_one(bad2, xb2, sc2, ctrl_fine)
            bad3 <- intersect(bad_local, which(!is.finite(err_r) | err_r >= 0.025))
            if (length(bad3)) split_integrate(bad3, ctrl_fine)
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

