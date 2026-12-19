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
      # Detect separated concentrations (recursive local-scale gaps) and sharp
      # embedded modes via a direct vectorized kernel scan across segment draws
      # on both sorted-x global rows (row-order invariant; catches 1-draw shared
      # spikes) and local x-nearest rows (catches row-dependent conditional
      # mixtures whose narrow weight concentrates on local rows).
      cluster_cuts <- numeric(0)
      if (length(x_pool) >= 6L) {
        xs <- sort(x_pool)
        n_xs <- length(xs)
        min_side <- max(3L, as.integer(floor(0.005 * n_xs)))
        r_ord <- r[order(x[r], ids[r])]
        x_r_ord <- x[r_ord]
        nr_ord <- length(r_ord)
        r_glob <- r_ord[unique(round(seq(1, nr_ord, length.out = min(5L, nr_ord))))]
        nr_glob <- length(r_glob)
        k_loc <- min(3L, nr_ord)
        min_lo <- min(lower[r])
        max_hi <- max(upper[r])
        local_rows_mat <- function(z_pts) {
          pos <- findInterval(z_pts, x_r_ord)
          s_idx <- pmax(1L, pmin(nr_ord - k_loc + 1L, pos - as.integer(floor((k_loc - 1L) / 2L))))
          matrix(r_ord[outer(seq_len(k_loc) - 1L, s_idx, "+")], nrow = k_loc, ncol = length(z_pts))
        }
        eval_drops <- function(z_pts, d_val, seg_lo, seg_hi, row_mat, h0_mat = NULL) {
          nr_m <- nrow(row_mat)
          nz <- length(z_pts)
          rows_rep <- as.integer(row_mat)
          z_rep <- rep(z_pts, each = nr_m)
          lo_rep <- lower[rows_rep]
          hi_rep <- upper[rows_rep]
          if (is.null(h0_mat)) {
            ok0 <- z_rep > lo_rep & z_rep < hi_rep
            h0_vec <- rep(NA_real_, length(z_rep))
            if (any(ok0)) h0_vec[ok0] <- kernel(rows_rep[ok0], z_rep[ok0])
            h0_mat <- matrix(h0_vec, nrow = nr_m, ncol = nz)
          }
          int_l <- is.finite(seg_lo) & seg_lo > lo_rep
          int_r <- is.finite(seg_hi) & seg_hi < hi_rep
          zl <- ifelse(int_l, pmax(seg_lo, z_rep - d_val), z_rep - d_val)
          zr <- ifelse(int_r, pmin(seg_hi, z_rep + d_val), z_rep + d_val)
          in_l <- ifelse(int_l, zl < z_rep, zl > lo_rep) & zl < hi_rep
          in_r <- ifelse(int_r, zr > z_rep, zr < hi_rep) & zr > lo_rep
          hl <- rep(NA_real_, length(z_rep))
          hr <- rep(NA_real_, length(z_rep))
          if (any(in_l)) hl[in_l] <- kernel(rows_rep[in_l], zl[in_l])
          if (any(in_r)) hr[in_r] <- kernel(rows_rep[in_r], zr[in_r])
          h0_vec <- as.numeric(h0_mat)
          dl <- ifelse(in_l & is.finite(h0_vec) & is.finite(hl), h0_vec - hl, NA_real_)
          dr <- ifelse(in_r & is.finite(h0_vec) & is.finite(hr), h0_vec - hr, NA_real_)
          two_sided <- (in_l | int_l) & (in_r | int_r)
          dv <- ifelse(two_sided, pmin(dl, dr), ifelse(in_l, dl, dr))
          d_mat <- matrix(dv, nrow = nr_m, ncol = nz)
          meds <- apply(d_mat, 2L, function(col) {
            fin <- col[is.finite(col)]
            if (!length(fin)) NA_real_ else stats::median(fin)
          })
          maxs <- apply(d_mat, 2L, function(col) {
            fin <- col[is.finite(col)]
            if (!length(fin)) NA_real_ else max(fin)
          })
          # Retain already-evaluated adjacent probes that jump > 1.5 log-units above
          # linear extrapolation from the opposite side, rejecting monotone tail slopes
          # while capturing off-center narrow peaks hit by a probe.
          both_e <- in_l & in_r & is.finite(h0_vec) & is.finite(hl) & is.finite(hr)
          elev_z <- numeric(0)
          elev_g <- numeric(0)
          if (any(both_e)) {
            be <- which(both_e)
            step_l <- z_rep[be] - zl[be]
            step_r <- zr[be] - z_rep[be]
            ex_l <- (hl[be] - h0_vec[be]) - pmax(0, (h0_vec[be] - hr[be]) * (step_l / step_r))
            ex_r <- (hr[be] - h0_vec[be]) - pmax(0, (h0_vec[be] - hl[be]) * (step_r / step_l))
            b_min_e <- 1e-4 * scale
            gl <- which((hl[be] - h0_vec[be] > 1.5) & (ex_l > 0.8) &
                          (!is.finite(lo_rep[be]) | (zl[be] - lo_rep[be]) > b_min_e) &
                          (!is.finite(hi_rep[be]) | (hi_rep[be] - zl[be]) > b_min_e))
            gr <- which((hr[be] - h0_vec[be] > 1.5) & (ex_r > 0.8) &
                          (!is.finite(lo_rep[be]) | (zr[be] - lo_rep[be]) > b_min_e) &
                          (!is.finite(hi_rep[be]) | (hi_rep[be] - zr[be]) > b_min_e))
            if (length(gl)) {
              elev_z <- c(elev_z, zl[be[gl]])
              elev_g <- c(elev_g, ex_l[gl])
            }
            if (length(gr)) {
              elev_z <- c(elev_z, zr[be[gr]])
              elev_g <- c(elev_g, ex_r[gr])
            }
          }
          side_l <- if (nz == 1L && any(in_l & is.finite(hl))) stats::median(hl[in_l & is.finite(hl)]) else NA_real_
          side_r <- if (nz == 1L && any(in_r & is.finite(hr))) stats::median(hr[in_r & is.finite(hr)]) else NA_real_
          list(med = meds, max = maxs, d_mat = d_mat, h0 = h0_mat,
               elev_z = elev_z, elev_g = elev_g,
               side_l = side_l, side_r = side_r)
        }
        segs <- list(list(i1 = 1L, i2 = n_xs, lo = -Inf, hi = Inf))
        cuts_acc <- numeric(0)
        drop_z_acc <- numeric(0)
        drop_g_acc <- numeric(0)
        elev_z_acc <- numeric(0)
        elev_g_acc <- numeric(0)
        merge_acc <- function(cur_z, cur_g, new_z, new_g, min_sep = 0) {
          if (!length(new_z)) return(list(z = cur_z, g = cur_g))
          ok <- is.finite(new_z) & is.finite(new_g)
          if (!any(ok)) return(list(z = cur_z, g = cur_g))
          tz <- c(cur_z, new_z[ok])
          tg <- c(cur_g, new_g[ok])
          ord <- order(-tg, tz)
          tz <- tz[ord]
          tg <- tg[ord]
          if (min_sep > 0) {
            kept_z <- numeric(0)
            kept_g <- numeric(0)
            for (ii in seq_along(tz)) {
              if (!length(kept_z) || all(abs(tz[ii] - kept_z) > min_sep)) {
                kept_z <- c(kept_z, tz[ii])
                kept_g <- c(kept_g, tg[ii])
                if (length(kept_z) >= 64L) break
              }
            }
            tz <- kept_z
            tg <- kept_g
          } else {
            keep <- !duplicated(tz)
            tz <- tz[keep]
            tg <- tg[keep]
            if (length(tz) > 64L) {
              tz <- tz[seq_len(64L)]
              tg <- tg[seq_len(64L)]
            }
          }
          list(z = tz, g = tg)
        }
        record_drop <- function(dz, dg, min_sep = 0) {
          res <- merge_acc(drop_z_acc, drop_g_acc, dz, dg, min_sep)
          drop_z_acc <<- res$z
          drop_g_acc <<- res$g
          invisible(NULL)
        }
        record_elev <- function(ez, eg, min_sep = 0) {
          res <- merge_acc(elev_z_acc, elev_g_acc, ez, eg, min_sep)
          elev_z_acc <<- res$z
          elev_g_acc <<- res$g
          invisible(NULL)
        }
        # Initial own-row geometric screen across all non-direct, non-exact rows
        # in the current stratum so an observed draw from a minority or shared
        # narrow peak registers its own-kernel drop before recursive splits or
        # candidate subsampling can discard it.
        pool_idx <- if (is.null(stratum)) {
          which(!direct_mask & !exact)
        } else {
          which(!direct_mask & !exact & stratum == st_val)
        }
        if (length(pool_idx) >= 2L) {
          z_own <- x[pool_idx]
          lo_own <- lower[pool_idx]
          hi_own <- upper[pool_idx]
          ok0_own <- z_own > lo_own & z_own < hi_own
          if (any(ok0_own)) {
            p_ok <- pool_idx[ok0_own]
            z0 <- z_own[ok0_own]
            lo0 <- lo_own[ok0_own]
            hi0 <- hi_own[ok0_own]
            h0_own <- kernel(p_ok, z0)
            fin0 <- is.finite(h0_own)
            if (any(fin0)) {
              p_ok <- p_ok[fin0]
              z0 <- z0[fin0]
              lo0 <- lo0[fin0]
              hi0 <- hi0[fin0]
              h0_own <- h0_own[fin0]
              b_min_own <- 1e-4 * scale
              own_drop_z <- numeric(0)
              own_drop_g <- numeric(0)
              own_elev_z <- numeric(0)
              own_elev_g <- numeric(0)
              for (d_own in c(0.0015, 0.005, 0.015, 0.04) * scale) {
                zl <- z0 - d_own
                zr <- z0 + d_own
                in_l <- zl > lo0 & zl < hi0
                in_r <- zr > lo0 & zr < hi0
                hl <- rep(NA_real_, length(p_ok))
                hr <- rep(NA_real_, length(p_ok))
                if (any(in_l)) hl[in_l] <- kernel(p_ok[in_l], zl[in_l])
                if (any(in_r)) hr[in_r] <- kernel(p_ok[in_r], zr[in_r])
                both_ok <- in_l & in_r & is.finite(hl) & is.finite(hr)
                if (any(both_ok)) {
                  ib <- which(both_ok)
                  dv <- pmin(h0_own[ib] - hl[ib], h0_own[ib] - hr[ib])
                  hit <- which(dv > 0.6)
                  if (length(hit)) {
                    ih <- ib[hit]
                    own_drop_z <- c(own_drop_z, z0[ih])
                    own_drop_g <- c(own_drop_g, dv[hit])
                  }
                  ex_l <- (hl[ib] - h0_own[ib]) - pmax(0, h0_own[ib] - hr[ib])
                  ex_r <- (hr[ib] - h0_own[ib]) - pmax(0, h0_own[ib] - hl[ib])
                  gl <- which((hl[ib] - h0_own[ib] > 1.5) & (ex_l > 0.8) &
                                (!is.finite(lo0[ib]) | (zl[ib] - lo0[ib]) > b_min_own) &
                                (!is.finite(hi0[ib]) | (hi0[ib] - zl[ib]) > b_min_own))
                  if (length(gl)) {
                    own_elev_z <- c(own_elev_z, zl[ib[gl]])
                    own_elev_g <- c(own_elev_g, ex_l[gl])
                  }
                  gr <- which((hr[ib] - h0_own[ib] > 1.5) & (ex_r > 0.8) &
                                (!is.finite(lo0[ib]) | (zr[ib] - lo0[ib]) > b_min_own) &
                                (!is.finite(hi0[ib]) | (hi0[ib] - zr[ib]) > b_min_own))
                  if (length(gr)) {
                    own_elev_z <- c(own_elev_z, zr[ib[gr]])
                    own_elev_g <- c(own_elev_g, ex_r[gr])
                  }
                }
              }
              if (length(own_drop_z)) {
                record_drop(own_drop_z, own_drop_g, min_sep = 0.005 * scale)
              }
              if (length(own_elev_z)) {
                record_elev(own_elev_z, own_elev_g, min_sep = 0.005 * scale)
              }
            }
          }
        }
        for (depth in 1:6) {
          next_segs <- list()
          split_any <- FALSE
          for (sg in segs) {
            i1 <- sg$i1
            i2 <- sg$i2
            m_sg <- i2 - i1 + 1L
            if (m_sg < 2L || length(cuts_acc) >= 14L) {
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
              cand_g <- which(gaps > max(0.5, 4.5 / sqrt(m_sg)) * sd_sg)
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
              if (m_sg <= 500L) {
                z_cand <- unique(x_sg)
              } else {
                z_base <- x_sg[unique(round(seq(1, m_sg, length.out = 400L)))]
                x_r_seg <- unique(x_r_ord[x_r_ord >= x_sg[1L] & x_r_ord <= x_sg[m_sg]])
                if (length(x_r_seg) > 2000L) {
                  x_r_seg <- x_r_seg[unique(round(seq(1, length(x_r_seg), length.out = 2000L)))]
                }
                z_cand <- sort(unique(c(z_base, x_r_seg)))
              }
              if (length(z_cand) >= 2L) {
                nz_c <- length(z_cand)
                rm_glob <- matrix(r_glob, nrow = nr_glob, ncol = nz_c)
                sc0a <- eval_drops(z_cand, 0.0015 * sd_sg, sg$lo, sg$hi, rm_glob)
                sc0b <- eval_drops(z_cand, 0.005 * sd_sg, sg$lo, sg$hi, rm_glob, h0_mat = sc0a$h0)
                sc1 <- eval_drops(z_cand, 0.015 * sd_sg, sg$lo, sg$hi, rm_glob, h0_mat = sc0a$h0)
                sc_mid <- eval_drops(z_cand, 0.04 * sd_sg, sg$lo, sg$hi, rm_glob, h0_mat = sc0a$h0)
                sc2 <- eval_drops(z_cand, 0.12 * sd_sg, sg$lo, sg$hi, rm_glob, h0_mat = sc0a$h0)
                sc_narrow_max <- pmax(
                  ifelse(is.finite(sc0a$max), sc0a$max, -Inf),
                  ifelse(is.finite(sc0b$max), sc0b$max, -Inf),
                  ifelse(is.finite(sc1$max), sc1$max, -Inf),
                  ifelse(is.finite(sc_mid$max), sc_mid$max, -Inf)
                )
                sc_drop_max <- pmax(
                  ifelse(is.finite(sc_narrow_max) & sc_narrow_max > 0.6, sc_narrow_max, -Inf),
                  ifelse(is.finite(sc2$max) & sc2$max > 1.5, sc2$max, -Inf)
                )
                sc_hit <- which(is.finite(sc_drop_max))
                elev_sep <- min(0.005 * sd_sg, 0.005 * scale)
                if (length(sc_hit)) {
                  record_drop(z_cand[sc_hit], sc_drop_max[sc_hit], min_sep = elev_sep)
                }
                record_elev(
                  c(sc0a$elev_z, sc0b$elev_z, sc1$elev_z, sc_mid$elev_z, sc2$elev_z),
                  c(sc0a$elev_g, sc0b$elev_g, sc1$elev_g, sc_mid$elev_g, sc2$elev_g),
                  min_sep = elev_sep
                )
                glob_narrow <- pmax(
                  ifelse(is.finite(sc0a$med), sc0a$med, -Inf),
                  ifelse(is.finite(sc0b$med), sc0b$med, -Inf),
                  ifelse(is.finite(sc1$med), sc1$med, -Inf),
                  ifelse(is.finite(sc_mid$med), sc_mid$med, -Inf)
                )
                glob_score <- pmax(
                  ifelse(is.finite(glob_narrow) & glob_narrow > 0.6, glob_narrow, -Inf),
                  ifelse(is.finite(sc2$med) & sc2$med > 1.5, sc2$med, -Inf)
                )
                hits_glob <- which(is.finite(glob_score))
                j_best <- NA_integer_
                if (length(hits_glob)) {
                  j_best <- hits_glob[which.max(glob_score[hits_glob])]
                  z_peak <- z_cand[j_best]
                  r_peak <- r_glob
                  h0_peak <- sc0a$h0[, j_best, drop = FALSE]
                } else {
                  rm_loc <- local_rows_mat(z_cand)
                  sl0a <- eval_drops(z_cand, 0.0015 * sd_sg, sg$lo, sg$hi, rm_loc)
                  sl0b <- eval_drops(z_cand, 0.005 * sd_sg, sg$lo, sg$hi, rm_loc, h0_mat = sl0a$h0)
                  sl1 <- eval_drops(z_cand, 0.015 * sd_sg, sg$lo, sg$hi, rm_loc, h0_mat = sl0a$h0)
                  sl2 <- eval_drops(z_cand, 0.04 * sd_sg, sg$lo, sg$hi, rm_loc, h0_mat = sl0a$h0)
                  sl_narrow_max <- pmax(
                    ifelse(is.finite(sl0a$max), sl0a$max, -Inf),
                    ifelse(is.finite(sl0b$max), sl0b$max, -Inf),
                    ifelse(is.finite(sl1$max), sl1$max, -Inf),
                    ifelse(is.finite(sl2$max), sl2$max, -Inf)
                  )
                  sl_hit <- which(is.finite(sl_narrow_max) & sl_narrow_max > 0.6)
                  if (length(sl_hit)) {
                    record_drop(z_cand[sl_hit], sl_narrow_max[sl_hit], min_sep = elev_sep)
                  }
                  record_elev(
                    c(sl0a$elev_z, sl0b$elev_z, sl1$elev_z, sl2$elev_z),
                    c(sl0a$elev_g, sl0b$elev_g, sl1$elev_g, sl2$elev_g),
                    min_sep = elev_sep
                  )
                  loc_med <- pmax(
                    ifelse(is.finite(sl0a$med), sl0a$med, -Inf),
                    ifelse(is.finite(sl0b$med), sl0b$med, -Inf),
                    ifelse(is.finite(sl1$med), sl1$med, -Inf),
                    ifelse(is.finite(sl2$med), sl2$med, -Inf)
                  )
                  hits_loc <- which(is.finite(loc_med) & loc_med > 0.6)
                  if (length(hits_loc)) {
                    j_best <- hits_loc[which.max(loc_med[hits_loc])]
                    z_peak <- z_cand[j_best]
                    r_peak <- rm_loc[, j_best]
                    h0_peak <- sl0a$h0[, j_best, drop = FALSE]
                  } else {
                    # Minority-state fallback: when neither global nor local medians
                    # fire, collect distinct candidates where any screened row shows a
                    # sharp narrow-scale drop or any retained adjacent probe (including
                    # from earlier recursive depths) jumped > 1.5 log-units above its
                    # center, and confirm >= 2 remote rows share a sharp peak there.
                    comb_narrow <- pmax(sc_narrow_max, sl_narrow_max)
                    comb_score <- pmax(
                      ifelse(is.finite(comb_narrow) & comb_narrow > 0.6, comb_narrow, -Inf),
                      ifelse(is.finite(sc2$max) & sc2$max > 1.5, sc2$max, -Inf)
                    )
                    cand_min <- which(is.finite(comb_score))
                    in_sg_d <- if (length(drop_z_acc)) {
                      which(is.finite(drop_z_acc) & drop_z_acc > sg$lo & drop_z_acc < sg$hi)
                    } else integer(0)
                    pool_dz <- c(if (length(cand_min)) z_cand[cand_min],
                                 if (length(in_sg_d)) drop_z_acc[in_sg_d])
                    pool_dg <- c(if (length(cand_min)) comb_score[cand_min],
                                 if (length(in_sg_d)) drop_g_acc[in_sg_d])
                    z_try <- numeric(0)
                    if (length(pool_dz)) {
                      ord_d <- order(-pool_dg, pool_dz)
                      for (jj in ord_d) {
                        zp <- pool_dz[jj]
                        if (!length(z_try) || all(abs(zp - z_try) > 0.04 * sd_sg)) {
                          z_try <- c(z_try, zp)
                          if (length(z_try) >= 12L) break
                        }
                      }
                    }
                    if (length(elev_z_acc)) {
                      in_sg_e <- which(is.finite(elev_z_acc) & elev_z_acc > sg$lo & elev_z_acc < sg$hi)
                      if (length(in_sg_e)) {
                        ord_e <- in_sg_e[order(-elev_g_acc[in_sg_e], elev_z_acc[in_sg_e])]
                        n_add <- 0L
                        for (ee in ord_e) {
                          ze <- elev_z_acc[ee]
                          if (!length(z_try) || all(abs(ze - z_try) > 0.04 * sd_sg)) {
                            z_try <- c(z_try, ze)
                            n_add <- n_add + 1L
                            if (n_add >= 8L) break
                          }
                        }
                      }
                    }
                    if (length(z_try)) {
                      nr_chk <- if (length(z_try) <= 8L) min(200L, nr_ord) else min(100L, nr_ord)
                      r_chk <- r_ord[unique(round(seq(1, nr_ord, length.out = nr_chk)))]
                      nr_chk <- length(r_chk)
                      rm_chk <- matrix(r_chk, nrow = nr_chk, ncol = length(z_try))
                      ck0a <- eval_drops(z_try, 0.0015 * sd_sg, sg$lo, sg$hi, rm_chk)
                      ck0b <- eval_drops(z_try, 0.005 * sd_sg, sg$lo, sg$hi, rm_chk, h0_mat = ck0a$h0)
                      ck1 <- eval_drops(z_try, 0.015 * sd_sg, sg$lo, sg$hi, rm_chk, h0_mat = ck0a$h0)
                      ck2 <- eval_drops(z_try, 0.04 * sd_sg, sg$lo, sg$hi, rm_chk, h0_mat = ck0a$h0)
                      dm_chk <- pmax(
                        ifelse(is.finite(ck0a$d_mat), ck0a$d_mat, -Inf),
                        ifelse(is.finite(ck0b$d_mat), ck0b$d_mat, -Inf),
                        ifelse(is.finite(ck1$d_mat), ck1$d_mat, -Inf),
                        ifelse(is.finite(ck2$d_mat), ck2$d_mat, -Inf)
                      )
                      is_remote <- abs(outer(x[r_chk], z_try, "-")) > 0.08 * sd_sg
                      hit_mat <- is_remote & is.finite(dm_chk) & (dm_chk > 0.6)
                      n_hits <- colSums(hit_mat)
                      ok_min <- which(n_hits >= 2L)
                      if (length(ok_min)) {
                        k_best <- ok_min[which.max(n_hits[ok_min])]
                        z_peak <- z_try[k_best]
                        h_rows <- r_chk[which(is.finite(dm_chk[, k_best]) & dm_chk[, k_best] > 0.6)]
                        r_peak <- h_rows[unique(round(seq(1, length(h_rows), length.out = min(5L, length(h_rows)))))]
                        h0_peak <- ck0a$h0[match(r_peak, r_chk), k_best, drop = FALSE]
                        j_best <- 1L
                      }
                    }
                  }
                }
                if (!is.na(j_best)) {
                  rm_peak <- matrix(r_peak, nrow = length(r_peak), ncol = 1L)
                  lo_p <- lower[r_peak]
                  hi_p <- upper[r_peak]
                  int_l_p <- is.finite(sg$lo) & sg$lo > lo_p
                  int_r_p <- is.finite(sg$hi) & sg$hi < hi_p
                  near_outer <- any((!int_l_p & (z_peak - 0.001 * sd_sg) < lo_p) |
                                    (!int_r_p & (z_peak + 0.001 * sd_sg) > hi_p))
                  d_fine <- (if (near_outer) c(0.001, 0.0015, 0.003, 0.005, 0.01, 0.015, 0.03, 0.04, 0.09, 0.12, 0.15)
                             else c(0.0003, 0.001, 0.0015, 0.003, 0.005, 0.01, 0.015, 0.03, 0.04, 0.09, 0.12, 0.15)) * sd_sg
                  refine_peak <- function(zp, h0p, allow_recenter) {
                    dh <- NA_real_
                    dh_soft <- NA_real_
                    h0_med <- stats::median(h0p[is.finite(h0p)])
                    best_h <- h0_med
                    best_z <- NA_real_
                    for (d_f in d_fine) {
                      ev_f <- eval_drops(zp, d_f, sg$lo, sg$hi, rm_peak, h0_mat = h0p)
                      dr_f <- ev_f$med
                      if (allow_recenter) {
                        if (is.finite(ev_f$side_l) && ev_f$side_l > best_h) {
                          zl_c <- zp - d_f
                          if (zl_c > sg$lo && zl_c < sg$hi && all(zl_c > lo_p & zl_c < hi_p)) {
                            best_h <- ev_f$side_l
                            best_z <- zl_c
                          }
                        }
                        if (is.finite(ev_f$side_r) && ev_f$side_r > best_h) {
                          zr_c <- zp + d_f
                          if (zr_c > sg$lo && zr_c < sg$hi && all(zr_c > lo_p & zr_c < hi_p)) {
                            best_h <- ev_f$side_r
                            best_z <- zr_c
                          }
                        }
                      }
                      if (is.na(dh_soft) && d_f <= 0.045 * sd_sg && is.finite(dr_f) && dr_f > 0.6) {
                        dh_soft <- d_f
                      }
                      if (is.finite(dr_f) && dr_f > 1.5) {
                        dh <- d_f
                        break
                      }
                    }
                    if (allow_recenter && is.finite(best_z) && is.finite(h0_med) && best_h > h0_med + 0.5) {
                      h0_new <- matrix(kernel(r_peak, rep(best_z, length(r_peak))), ncol = 1L)
                      res2 <- refine_peak(best_z, h0_new, FALSE)
                      if (is.finite(res2$d_hit)) return(res2)
                    }
                    list(z_peak = zp, d_hit = if (is.finite(dh)) dh else dh_soft)
                  }
                  ref_p <- refine_peak(z_peak, h0_peak, !near_outer)
                  z_peak <- ref_p$z_peak
                  d_hit <- ref_p$d_hit
                  if (is.finite(d_hit)) {
                    pad <- 4 * d_hit
                    c_lo <- z_peak - pad
                    c_hi <- z_peak + pad
                    b_min <- 1e-4 * scale
                    local_cuts <- numeric(0)
                    if (c_lo > min_lo && c_lo > sg$lo &&
                        (!is.finite(min_lo) || (c_lo - min_lo) > b_min) &&
                        (!is.finite(max_hi) || (max_hi - c_lo) > b_min)) {
                      local_cuts <- c(local_cuts, c_lo)
                    }
                    if (c_hi < max_hi && c_hi < sg$hi &&
                        (!is.finite(max_hi) || (max_hi - c_hi) > b_min) &&
                        (!is.finite(min_lo) || (c_hi - min_lo) > b_min)) {
                      local_cuts <- c(local_cuts, c_hi)
                    }
                    if (length(local_cuts)) {
                      cuts_acc <- c(cuts_acc, local_cuts)
                      cut_lo <- max(sg$lo, c_lo)
                      cut_hi <- min(sg$hi, c_hi)
                      if (length(drop_z_acc)) {
                        keep_dz <- !(drop_z_acc > cut_lo & drop_z_acc < cut_hi)
                        drop_z_acc <- drop_z_acc[keep_dz]
                        drop_g_acc <- drop_g_acc[keep_dz]
                      }
                      if (length(elev_z_acc)) {
                        keep_ez <- !(elev_z_acc > cut_lo & elev_z_acc < cut_hi)
                        elev_z_acc <- elev_z_acc[keep_ez]
                        elev_g_acc <- elev_g_acc[keep_ez]
                      }
                      split_any <- TRUE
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
                      next
                    }
                  }
                }
              }
            }
            next_segs[[length(next_segs) + 1L]] <- sg
          }
          segs <- next_segs
          if (!split_any) break
        }
        if (length(cuts_acc)) {
          cluster_cuts <- sort(unique(cuts_acc))
        }
      }
      # Log-boundary substitution x = a + (b - a) * exp(-t) (or b - (b - a) * exp(-t))
      # turns integrable algebraic endpoint singularities (e.g. Gamma(shape < 1), Beta)
      # into smooth exponentially decaying integrands on t in (0, Inf).
      integrate_log_boundary <- function(r_idx, lo_v, hi_v, side_left) {
        w_v <- hi_v - lo_v
        lw_v <- log(w_v)
        lk_t <- if (side_left) {
          function(loc_i, t) {
            xv <- lo_v[loc_i] + w_v[loc_i] * exp(-t)
            ok <- is.finite(xv) & xv > lo_v[loc_i] & xv < hi_v[loc_i]
            out <- rep(-Inf, length(t))
            if (any(ok)) out[ok] <- kernel(r_idx[loc_i[ok]], xv[ok]) + lw_v[loc_i[ok]] - t[ok]
            out
          }
        } else {
          function(loc_i, t) {
            xv <- hi_v[loc_i] - w_v[loc_i] * exp(-t)
            ok <- is.finite(xv) & xv > lo_v[loc_i] & xv < hi_v[loc_i]
            out <- rep(-Inf, length(t))
            if (any(ok)) out[ok] <- kernel(r_idx[loc_i[ok]], xv[ok]) + lw_v[loc_i[ok]] - t[ok]
            out
          }
        }
        m_sub <- length(r_idx)
        .ordinate_integrate(
          lk_t, seq_len(m_sub), rep(0, m_sub), rep(4, m_sub),
          rep(0, m_sub), rep(Inf, m_sub), control, "tangent",
          method = method, allow_zero = TRUE
        )
      }
      spike_r <- rep(FALSE, length(r))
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
          w_cl <- if (is.finite(edges[cl]) && is.finite(edges[cl + 1L])) 0.2 * (edges[cl + 1L] - edges[cl]) else scale
          if (length(x_cl)) {
            c_cl <- stats::median(x_cl)
            sd_cl <- stats::sd(x_cl)
            s_cl <- if (is.finite(sd_cl) && sd_cl > 0) max(1e-8 * scale, sd_cl) else max(1e-8 * scale, min(scale, w_cl))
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
            s_cl <- max(1e-8 * scale, min(scale, w_cl))
          }
          res_cl <- .ordinate_integrate(
            kernel, r[ok_cl], rep(c_cl, length(ok_cl)), rep(s_cl, length(ok_cl)),
            lo_cl[ok_cl], hi_cl[ok_cl], control, normalization_chart,
            method = method, allow_zero = TRUE
          )
          lm_cl <- res_cl$log_mass
          err_cl <- res_cl$error
          sp_cl <- res_cl$spike
          points <- max(points, res_cl$points)
          # Retry finite boundary and near-boundary pieces showing > 0.5% error with
          # a log-boundary change of variables to resolve integrable endpoint singularities.
          is_fin_b <- is.finite(lo_cl[ok_cl]) & is.finite(hi_cl[ok_cl])
          w_fin <- hi_cl[ok_cl] - lo_cl[ok_cl]
          is_lo_out <- is_fin_b & is.finite(lower[r[ok_cl]]) & ((lo_cl[ok_cl] - lower[r[ok_cl]]) <= 0.05 * w_fin)
          is_hi_out <- is_fin_b & is.finite(upper[r[ok_cl]]) & ((upper[r[ok_cl]] - hi_cl[ok_cl]) <= 0.05 * w_fin)
          need_lb <- which((!is.finite(err_cl) | err_cl >= 0.005) & (is_lo_out | is_hi_out))
          if (length(need_lb)) {
            lb_left <- need_lb[is_lo_out[need_lb] & !is_hi_out[need_lb]]
            lb_right <- need_lb[!is_lo_out[need_lb] & is_hi_out[need_lb]]
            lb_both <- need_lb[is_lo_out[need_lb] & is_hi_out[need_lb]]
            apply_lb <- function(loc_sub, res_lb) {
              points <<- max(points, res_lb$points)
              take <- is.finite(res_lb$error) & res_lb$error < err_cl[loc_sub] &
                (!is.finite(lm_cl[loc_sub]) | !is.finite(err_cl[loc_sub]) | res_lb$log_mass >= lm_cl[loc_sub] - 1e-4) &
                (!sp_cl[loc_sub] | res_lb$log_mass > lm_cl[loc_sub] + 0.01)
              if (any(take)) {
                lm_cl[loc_sub[take]] <<- res_lb$log_mass[take]
                err_cl[loc_sub[take]] <<- res_lb$error[take]
                sp_cl[loc_sub[take]] <<- FALSE
              }
            }
            if (length(lb_left)) {
              idx_l <- ok_cl[lb_left]
              apply_lb(lb_left, integrate_log_boundary(r[idx_l], lo_cl[idx_l], hi_cl[idx_l], TRUE))
            }
            if (length(lb_right)) {
              idx_r <- ok_cl[lb_right]
              apply_lb(lb_right, integrate_log_boundary(r[idx_r], lo_cl[idx_r], hi_cl[idx_r], FALSE))
            }
            if (length(lb_both)) {
              idx_b <- ok_cl[lb_both]
              mid_b <- 0.5 * (lo_cl[idx_b] + hi_cl[idx_b])
              r1 <- integrate_log_boundary(r[idx_b], lo_cl[idx_b], mid_b, TRUE)
              r2 <- integrate_log_boundary(r[idx_b], mid_b, hi_cl[idx_b], FALSE)
              top_b <- pmax(r1$log_mass, r2$log_mass)
              ok_b <- is.finite(top_b)
              w1 <- ifelse(ok_b & is.finite(r1$log_mass), exp(r1$log_mass - top_b), 0)
              w2 <- ifelse(ok_b & is.finite(r2$log_mass), exp(r2$log_mass - top_b), 0)
              wt_b <- w1 + w2
              lm_b <- ifelse(ok_b & wt_b > 0, top_b + log(wt_b), -Inf)
              err_b <- ifelse(ok_b & wt_b > 0, (w1 * r1$error + w2 * r2$error) / wt_b, Inf)
              apply_lb(lb_both, list(log_mass = lm_b, error = err_b, points = max(r1$points, r2$points)))
            }
          }
          # If a narrow empirical scale on a wide or semi-infinite piece still fails to
          # stabilize, retry only flagged rows at the wider interval/global scale; when
          # the initial pass had a finite error, reject mass drops exceeding 1e-4.
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          s_wide <- min(scale, w_cl)
          if (length(bad_cl) && s_cl < 0.25 * s_wide) {
            rb_idx <- ok_cl[bad_cl]
            res_w <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), rep(s_wide, length(rb_idx)),
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = method, allow_zero = TRUE
            )
            points <- max(points, res_w$points)
            take <- is.finite(res_w$error) & res_w$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | !is.finite(err_cl[bad_cl]) | res_w$log_mass >= lm_cl[bad_cl] - 1e-4) &
              (!sp_cl[bad_cl] | res_w$log_mass > lm_cl[bad_cl] + 0.01)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_w$log_mass[take]
              err_cl[bad_cl[take]] <- res_w$error[take]
              sp_cl[bad_cl[take]] <- res_w$spike[take]
            }
          }
          # Symmetric retry when heavy-tailed outliers inflate sd(x_cl) far above mad(x_cl).
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          mad_cl <- if (length(x_cl) >= 2L) stats::mad(x_cl) else NA_real_
          if (length(bad_cl) && is.finite(mad_cl) && mad_cl > 0 && mad_cl < 0.25 * s_cl) {
            rb_idx <- ok_cl[bad_cl]
            res_m <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), rep(max(1e-8 * scale, mad_cl), length(rb_idx)),
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = method, allow_zero = TRUE
            )
            points <- max(points, res_m$points)
            take <- is.finite(res_m$error) & res_m$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | !is.finite(err_cl[bad_cl]) | res_m$log_mass >= lm_cl[bad_cl] - 1e-4) &
              (!sp_cl[bad_cl] | res_m$log_mass > lm_cl[bad_cl] + 0.01)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_m$log_mass[take]
              err_cl[bad_cl[take]] <- res_m$error[take]
              sp_cl[bad_cl[take]] <- res_m$spike[take]
            }
          }
          # On semi-infinite outer pieces, rows with conditional spread far wider
          # than the stratum scale can under-resolve at scale; retry flagged rows
          # at a wider tail scale while blocking any material (> 1.6%) mass drop.
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          if (length(bad_cl) && (is.infinite(edges[cl]) || is.infinite(edges[cl + 1L]))) {
            rb_idx <- ok_cl[bad_cl]
            s_tail <- pmax(abs(x[r[rb_idx]] - c_cl), 5 * max(s_cl, scale))
            res_tw <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), s_tail,
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = method, allow_zero = TRUE
            )
            points <- max(points, res_tw$points)
            take <- is.finite(res_tw$error) & res_tw$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | res_tw$log_mass >= lm_cl[bad_cl] - 0.016) &
              (!sp_cl[bad_cl] | res_tw$log_mass > lm_cl[bad_cl] + 0.01)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_tw$log_mass[take]
              err_cl[bad_cl[take]] <- res_tw$error[take]
              sp_cl[bad_cl[take]] <- res_tw$spike[take]
            }
          }
          lm_parts[ok_cl, cl] <- lm_cl
          err_parts[ok_cl, cl] <- err_cl
          if (any(sp_cl)) spike_r[ok_cl[sp_cl]] <- TRUE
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
          # Only propagate Inf from pieces carrying > 1e-12 share of total mass,
          # and never let a >= 1% mass piece with >= 5% unresolved error hide below 0.025.
          err_c <- ifelse(wm_c > 1e-12 * wt_c, wm_c * em_c, wm_c)
          w_err <- rowSums(err_c) / wt_c
          big_bad <- ifelse(wm_c >= 0.01 * wt_c & (!is.finite(em_c) | em_c >= 0.05), em_c, 0)
          err_r[ok_c] <- pmax(w_err, apply(big_bad, 1L, max))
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
        spike_r <- normalized$spike
        points <- max(points, normalized$points)
      }
      # Tail draws far from the marginal bulk or near a sharp conditional peak
      # (e.g. tau | retained random effects near 0) can compress the peak into a
      # tiny fraction of the tangent/logistic chart; adaptively retry only flagged
      # rows while never shrinking the global chart alone (which can drop a
      # distant mode on a multimodal conditional density).
      init_lm_raw <- lm_r
      has_cuts <- length(cluster_cuts) > 0L
      bad <- which(!is.finite(err_r) | err_r >= 0.025)
      if (length(bad)) {
        med <- stats::median(x_pool)
        init_res <- is.finite(lm_r) & is.finite(err_r) & err_r < 0.25
        max_lm <- ifelse(init_res, lm_r, -Inf)
        max_lm_err <- ifelse(init_res, err_r, Inf)
        if (has_cuts && exists("lm_parts", inherits = FALSE)) {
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
        sharp_at_x <- rep(FALSE, length(r))
        if (!has_cuts) {
          rb0 <- r[bad]
          xb0 <- x[rb0]
          lob0 <- lower[rb0]
          hib0 <- upper[rb0]
          d0 <- pmin(xb0 - lob0, hib0 - xb0)
          h0 <- pmin(0.05 * scale, ifelse(is.finite(d0) & d0 > 0, 0.25 * d0, 0.05 * scale))
          ok0 <- is.finite(h0) & h0 > 0 & (xb0 - h0 > lob0) & (xb0 + h0 < hib0)
          if (any(ok0)) {
            i0 <- which(ok0)
            r0 <- rb0[i0]; x0 <- xb0[i0]; hh0 <- h0[i0]
            fv0 <- tryCatch(kernel(c(r0, r0, r0), c(x0 - hh0, x0, x0 + hh0)), error = function(e) NULL)
            if (!is.null(fv0) && length(fv0) == 3L * length(i0)) {
              m0 <- length(i0)
              c0 <- -(fv0[(2L * m0 + 1L):(3L * m0)] - 2 * fv0[(m0 + 1L):(2L * m0)] + fv0[seq_len(m0)]) / (hh0 * hh0)
              is_sh <- is.finite(c0) & c0 > 25 / (scale * scale)
              if (any(is_sh)) sharp_at_x[bad[i0[is_sh]]] <- TRUE
            }
          }
        }
        update_best <- function(idx, cand_lm, cand_err, whole_support = FALSE) {
          fin_cand <- is.finite(cand_lm)
          if (!any(fin_cand)) return(invisible(NULL))
          # Track the largest mass seen by a reasonably resolved chart together
          # with its own error bound, so a coarse overestimate cannot veto a
          # tighter retry while a drop exceeding tight bounds is flagged.
          # A single whole-support retry must never discard mass already seen by
          # a piecewise cluster_cuts pass, nor discard a sharp local peak at x[r].
          seen_hi <- max_lm[idx]
          seen_err <- max_lm_err[idx]
          cand_e_fin <- ifelse(is.finite(cand_err), cand_err, 0)
          if (whole_support && has_cuts) {
            ref_hi <- pmax(seen_hi, ifelse(is.finite(init_lm_raw[idx]), init_lm_raw[idx], -Inf))
            tol_drop <- rep(1e-3, length(idx))
          } else {
            ref_hi <- seen_hi
            base_tol <- pmax(1e-3, 1.5 * (seen_err + cand_e_fin))
            tol_drop <- ifelse(sharp_at_x[idx], pmin(0.015, base_tol), base_tol)
          }
          mass_drop <- fin_cand & is.finite(ref_hi) & (cand_lm < ref_hi - tol_drop)
          eff_err <- cand_err
          if (any(mass_drop)) {
            eff_err[mass_drop] <- pmax(eff_err[mass_drop], abs(expm1(ref_hi[mass_drop] - cand_lm[mass_drop])))
          }
          resolved_cand <- fin_cand & is.finite(cand_err) & cand_err < 0.25
          spike_block <- whole_support & spike_r[idx] &
            (!is.finite(lm_r[idx]) | cand_lm <= lm_r[idx] + 0.01)
          better <- fin_cand & !mass_drop & !spike_block &
            ((!is.finite(err_r[idx]) & is.finite(eff_err)) | (eff_err < err_r[idx]))
          if (any(better)) {
            lm_r[idx[better]] <<- cand_lm[better]
            err_r[idx[better]] <<- eff_err[better]
            spike_r[idx[better]] <<- FALSE
          }
          # Update resolved-mass tracker: adopt higher resolved mass, or tighten
          # the reference when a lower-error candidate beats it within tolerance.
          upd_hi <- resolved_cand & !mass_drop & (!is.finite(seen_hi) | cand_lm > seen_hi |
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
          if (any(res$spike)) spike_r[idx[res$spike]] <<- TRUE
          update_best(idx, res$log_mass, res$error, whole_support = TRUE)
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
              bb_l <- ifelse(wl_c >= 0.01 * wt_c & (!is.finite(err_l[ok_c]) | err_l[ok_c] >= 0.05), err_l[ok_c], 0)
              bb_m <- ifelse(wm_c >= 0.01 * wt_c & (!is.finite(err_m[ok_c]) | err_m[ok_c] >= 0.05), err_m[ok_c], 0)
              bb_u <- ifelse(wu_c >= 0.01 * wt_c & (!is.finite(err_u[ok_c]) | err_u[ok_c] >= 0.05), err_u[ok_c], 0)
              err_comb[ok_c] <- pmax((c_l_e + c_m_e + c_u_e) / wt_c, bb_l, bb_m, bb_u)
            }
            update_best(idx_local, lm_comb, err_comb, whole_support = FALSE)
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
      # Unconditionally quantify unrepresentable IEEE-754 half-ULP tail mass at
      # every nonzero finite support boundary against the finalized total mass lm_r,
      # using exact-ULP geometric probes with convexity-adjusted / 2-term Prony
      # recovery so both single power laws and mixed singular tails are captured.
      probe_ulp_side <- function(r_vec, endpt_vec, opp_vec, is_lower) {
        m_u <- length(r_vec)
        out_lm <- rep(-Inf, m_u)
        e_abs <- abs(endpt_vec)
        w_sup <- abs(opp_vec - endpt_vec)
        nz <- is.finite(endpt_vec) & e_abs > 0 & is.finite(lm_r) & w_sup > 0
        if (!any(nz)) return(out_lm)
        loc <- which(nz)
        ev <- endpt_vec[loc]
        ea <- e_abs[loc]
        ws <- w_sup[loc]
        toward_zero <- if (is_lower) ev < 0 else ev > 0
        pow2 <- 2^floor(log2(ea))
        step <- ifelse(toward_zero & (ea == pow2), 0.5 * pow2, pow2) * .Machine$double.eps
        delta_ulp <- 0.5 * step
        tiny <- ws <= 100 * delta_ulp
        if (any(tiny)) out_lm[loc[tiny]] <- Inf
        ok <- which(!tiny)
        if (!length(ok)) return(out_lm)
        lo_ok <- loc[ok]; ev_o <- ev[ok]; ws_o <- ws[ok]; du_o <- delta_ulp[ok]
        sgn <- if (is_lower) 1 else -1
        # Standard 5-point exact power-of-2 ULP ladder (r_step = 8: 1, 8, 8^2, 8^3, 8^4 ULPs),
        # using held-out residual validation (tol = 1e-6) to select exact 1-, 2-, 3-, or
        # 4-component Prony extrapolation and falling back to a conservative floor only
        # when all orders fail validation.
        r_step <- 8
        log_r <- log(r_step)
        tol_p <- 1e-6
        wide_ok <- ws_o > 4 * 2 * r_step^4 * du_o
        if (any(wide_ok)) {
          iw <- which(wide_ok)
          lw <- lo_ok[iw]; rw <- r_vec[lw]; ev_w <- ev_o[iw]; ws_w <- ws_o[iw]; du_w <- du_o[iw]
          mults <- c(2, 2 * r_step, 2 * r_step^2, 2 * r_step^3, 2 * r_step^4)
          zs <- outer(du_w, mults, function(u, k) k * u)
          zs <- ev_w + sgn * zs
          dds <- abs(zs - ev_w)
          f_mat <- matrix(kernel(rep(rw, times = 5L), as.numeric(zs)), nrow = length(lw), ncol = 5L)
          g_mat <- f_mat + log(dds)
          has_g0 <- is.finite(g_mat[, 1L])
          if (any(has_g0)) {
            ig <- which(has_g0)
            g0 <- g_mat[ig, 1L]; g1 <- g_mat[ig, 2L]; g2 <- g_mat[ig, 3L]
            g3 <- g_mat[ig, 4L]; g4 <- g_mat[ig, 5L]
            a01 <- (g1 - g0) / log_r
            a12 <- (g2 - g1) / log_r
            bad_a <- !is.finite(a01) | a01 <= 0.01
            if (any(bad_a)) {
              sig_bad <- bad_a & (g0 - lm_r[lw[ig]] > -20)
              if (any(sig_bad)) out_lm[lw[ig[sig_bad]]] <- Inf
            }
            ok_a <- which(!bad_a)
            if (length(ok_a)) {
              ia <- ig[ok_a]
              g0v <- g0[ok_a]; g1v <- g1[ok_a]; g2v <- g2[ok_a]; g3v <- g3[ok_a]; g4v <- g4[ok_a]
              a01v <- a01[ok_a]; a12v <- a12[ok_a]
              curv <- ifelse(is.finite(a12v) & a12v > a01v, a12v - a01v, 0)
              lm_est <- rep(NA_real_, length(ok_a))
              lm_p_best <- rep(-Inf, length(ok_a))
              settled <- rep(FALSE, length(ok_a))
              # 1-term power law: validated against upward convexity at k = 4.
              res1 <- g4v - (g0v + 4 * a01v * log_r)
              is_single <- (curv <= 1e-4) & !is.na(res1) & (res1 < tol_p)
              if (any(is_single)) {
                lm_est[is_single] <- g0v[is_single] - a01v[is_single] * log(2) - log(a01v[is_single])
                settled[is_single] <- TRUE
              }
              # 2-component Prony on k = 0..3, validated at held-out k = 4.
              mix_i <- which(!settled & is.finite(g1v) & is.finite(g2v) & is.finite(g3v) & is.finite(g4v))
              if (length(mix_i)) {
                y0 <- rep(1, length(mix_i))
                y1 <- exp(g1v[mix_i] - g0v[mix_i])
                y2 <- exp(g2v[mix_i] - g0v[mix_i])
                y3 <- exp(g3v[mix_i] - g0v[mix_i])
                det_p <- y0 * y2 - y1 * y1
                ok_d <- is.finite(det_p) & det_p > 1e-14
                if (any(ok_d)) {
                  id <- which(ok_d)
                  c0 <- (y1[id] * y3[id] - y2[id] * y2[id]) / det_p[id]
                  c1 <- (y1[id] * y2[id] - y0[id] * y3[id]) / det_p[id]
                  disc <- c1 * c1 - 4 * c0
                  ok_r <- is.finite(disc) & disc > 0
                  if (any(ok_r)) {
                    ir <- id[ok_r]
                    sd_r <- sqrt(disc[ok_r])
                    l1 <- 0.5 * (-c1[ok_r] - sd_r)
                    l2 <- 0.5 * (-c1[ok_r] + sd_r)
                    ok_l <- is.finite(l1) & is.finite(l2) & l1 > 1 & l2 > l1
                    if (any(ok_l)) {
                      il <- which(ok_l)
                      al1 <- log(l1[il]) / log_r
                      al2 <- log(l2[il]) / log_r
                      B <- (y1[ir[il]] - y0[ir[il]] * l1[il]) / (l2[il] - l1[il])
                      A <- y0[ir[il]] - B
                      ok_p <- is.finite(A) & is.finite(B) & A > 0 & B > 0 & al1 > 0 & al2 > 0
                      if (any(ok_p)) {
                        ip <- which(ok_p)
                        idx_m <- mix_i[ir[il[ip]]]
                        lm_p2 <- g0v[idx_m] + log(A[ip] * 2^(-al1[ip]) / al1[ip] + B[ip] * 2^(-al2[ip]) / al2[ip])
                        lm_p_best[idx_m] <- pmax(lm_p_best[idx_m], lm_p2)
                        fit4 <- g0v[idx_m] + log(A[ip] * l1[il[ip]]^4 + B[ip] * l2[il[ip]]^4)
                        res4 <- abs(g4v[idx_m] - fit4)
                        ok_v2 <- is.finite(res4) & (res4 < tol_p)
                        if (any(ok_v2)) {
                          iv2 <- idx_m[ok_v2]
                          lm_est[iv2] <- lm_p2[ok_v2]
                          settled[iv2] <- TRUE
                        }
                      }
                    }
                  }
                }
              }
              # Lazy deduplicated higher-order Prony (K = 2, 3, 4) only for rows
              # unsettled by lower orders.
              fit_prony_order <- function(g_mat_ord, K_ord, log_step = log_r) {
                keys <- apply(g_mat_ord, 1L, paste, collapse = ",")
                u_pos <- which(!duplicated(keys))
                u_map <- match(keys, keys[u_pos])
                u_lm <- rep(-Inf, length(u_pos))
                u_ok <- rep(FALSE, length(u_pos))
                for (uu in seq_along(u_pos)) {
                  gv <- g_mat_ord[u_pos[uu], ]
                  yv <- exp(gv - gv[1L])
                  H <- outer(seq_len(K_ord), seq_len(K_ord), function(i, j) yv[i + j - 1L])
                  cc <- tryCatch(solve(H, -yv[(K_ord + 1L):(2L * K_ord)]), error = function(e) NULL)
                  if (is.null(cc) || any(!is.finite(cc))) next
                  rts <- polyroot(c(cc, 1))
                  if (any(abs(Im(rts)) >= 1e-5)) next
                  ll <- sort(Re(rts))
                  if (any(!is.finite(ll)) || any(ll <= 1) || any(diff(ll) <= 1e-9)) next
                  V <- outer(0:(K_ord - 1L), seq_len(K_ord), function(p, j) ll[j]^p)
                  ww <- tryCatch(solve(V, yv[seq_len(K_ord)]), error = function(e) NULL)
                  if (is.null(ww) || any(!is.finite(ww)) || any(ww <= 0)) next
                  als <- log(ll) / log_step
                  lm_pk <- gv[1L] + log(sum(ww * 2^(-als) / als))
                  fit_h <- gv[1L] + log(sum(ww * ll^(2L * K_ord)))
                  res_h <- abs(gv[2L * K_ord + 1L] - fit_h)
                  if (is.finite(lm_pk)) u_lm[uu] <- lm_pk
                  if (is.finite(lm_pk) && is.finite(res_h) && res_h < tol_p) u_ok[uu] <- TRUE
                }
                list(lm = u_lm[u_map], ok = u_ok[u_map])
              }
              g5_all <- rep(NA_real_, length(ok_a))
              g6_all <- rep(NA_real_, length(ok_a))
              rem3 <- which(!settled & is.finite(g1v) & is.finite(g2v) & is.finite(g3v) &
                              is.finite(g4v) & (ws_w[ia] > 4 * 2 * r_step^6 * du_w[ia]))
              if (length(rem3)) {
                ia3 <- ia[rem3]
                mults3 <- c(2 * r_step^5, 2 * r_step^6)
                zs3 <- ev_w[ia3] + sgn * outer(du_w[ia3], mults3, function(u, k) k * u)
                dds3 <- abs(zs3 - ev_w[ia3])
                f3 <- matrix(kernel(rep(rw[ia3], times = 2L), as.numeric(zs3)), nrow = length(rem3), ncol = 2L)
                g3m <- f3 + log(dds3)
                g5_all[rem3] <- g3m[, 1L]
                g6_all[rem3] <- g3m[, 2L]
                g_all3 <- cbind(g0v[rem3], g1v[rem3], g2v[rem3], g3v[rem3], g4v[rem3], g3m)
                fin3 <- apply(is.finite(g_all3), 1L, all)
                if (any(fin3)) {
                  fi3 <- which(fin3)
                  pr3 <- fit_prony_order(g_all3[fi3, , drop = FALSE], 3L, log_step = log_r)
                  r_hit <- rem3[fi3]
                  lm_p_best[r_hit] <- pmax(lm_p_best[r_hit], pr3$lm)
                  if (any(pr3$ok)) {
                    iv3 <- r_hit[pr3$ok]
                    lm_est[iv3] <- pr3$lm[pr3$ok]
                    settled[iv3] <- TRUE
                  }
                }
              }
              rem4 <- which(!settled & is.finite(g1v) & is.finite(g2v) & is.finite(g3v) &
                              is.finite(g4v) & is.finite(g5_all) & is.finite(g6_all) &
                              (ws_w[ia] > 4 * 2 * r_step^8 * du_w[ia]))
              if (length(rem4)) {
                ia4 <- ia[rem4]
                mults4 <- c(2 * r_step^7, 2 * r_step^8)
                zs4 <- ev_w[ia4] + sgn * outer(du_w[ia4], mults4, function(u, k) k * u)
                dds4 <- abs(zs4 - ev_w[ia4])
                f4 <- matrix(kernel(rep(rw[ia4], times = 2L), as.numeric(zs4)), nrow = length(rem4), ncol = 2L)
                g4m <- f4 + log(dds4)
                g_all4 <- cbind(g0v[rem4], g1v[rem4], g2v[rem4], g3v[rem4], g4v[rem4],
                                g5_all[rem4], g6_all[rem4], g4m)
                fin4 <- apply(is.finite(g_all4), 1L, all)
                if (any(fin4)) {
                  fi4 <- which(fin4)
                  pr4 <- fit_prony_order(g_all4[fi4, , drop = FALSE], 4L, log_step = log_r)
                  r_hit <- rem4[fi4]
                  lm_p_best[r_hit] <- pmax(lm_p_best[r_hit], pr4$lm)
                  if (any(pr4$ok)) {
                    iv4 <- r_hit[pr4$ok]
                    lm_est[iv4] <- pr4$lm[pr4$ok]
                    settled[iv4] <- TRUE
                  }
                }
              }
              # Closer-ladder retry (r_step = 4, up to 256x closer to the boundary)
              # only for unsettled rows where the conservative floor would materially
              # affect the tail diagnostic, reusing k = 0, 3, 6 (= r_step = 8 k = 0, 2, 4).
              un0 <- which(!settled)
              if (length(un0)) {
                lm_floor0 <- g0v[un0] - 0.01 * log(2) - log(0.01)
                need_c4 <- un0[which(is.finite(lm_floor0) &
                                     (lm_floor0 - lm_r[lw[ia[un0]]] >= log(1e-4)))]
                if (length(need_c4)) {
                  log_r4 <- log(4)
                  ia_c4 <- ia[need_c4]
                  # Evaluate k = 1, 2, 4, 5 at r_step = 4 (k = 0, 3, 6 reuse g0v, g2v, g4v).
                  mults_c4 <- c(2 * 4^1, 2 * 4^2, 2 * 4^4, 2 * 4^5)
                  zs_c4 <- ev_w[ia_c4] + sgn * outer(du_w[ia_c4], mults_c4, function(u, k) k * u)
                  dds_c4 <- abs(zs_c4 - ev_w[ia_c4])
                  f_c4 <- matrix(kernel(rep(rw[ia_c4], times = 4L), as.numeric(zs_c4)),
                                 nrow = length(need_c4), ncol = 4L)
                  gm_c4 <- f_c4 + log(dds_c4)
                  g_c4 <- cbind(g0v[need_c4], gm_c4[, 1L], gm_c4[, 2L], g2v[need_c4],
                                gm_c4[, 3L], gm_c4[, 4L], g4v[need_c4])
                  a01_4 <- (g_c4[, 2L] - g_c4[, 1L]) / log_r4
                  a12_4 <- (g_c4[, 3L] - g_c4[, 2L]) / log_r4
                  bad_4 <- !is.finite(a01_4) | a01_4 <= 0.01
                  if (any(bad_4)) {
                    ib4 <- need_c4[bad_4]
                    lm_est[ib4] <- Inf
                    settled[ib4] <- TRUE
                  }
                  ok_4 <- which(!bad_4)
                  if (length(ok_4)) {
                    r4_idx <- need_c4[ok_4]
                    curv_4 <- ifelse(is.finite(a12_4[ok_4]) & a12_4[ok_4] > a01_4[ok_4],
                                     a12_4[ok_4] - a01_4[ok_4], 0)
                    res1_4 <- g_c4[ok_4, 5L] - (g_c4[ok_4, 1L] + 4 * a01_4[ok_4] * log_r4)
                    is_s4 <- (curv_4 <= 1e-4) & !is.na(res1_4) & (res1_4 < tol_p)
                    if (any(is_s4)) {
                      is4_r <- r4_idx[is_s4]
                      lm_est[is4_r] <- g_c4[ok_4[is_s4], 1L] - a01_4[ok_4[is_s4]] * log(2) -
                        log(a01_4[ok_4[is_s4]])
                      settled[is4_r] <- TRUE
                    }
                    rem_c4_2 <- ok_4[!settled[r4_idx] &
                                       apply(is.finite(g_c4[ok_4, 1:5, drop = FALSE]), 1L, all)]
                    if (length(rem_c4_2)) {
                      pr_c4_2 <- fit_prony_order(g_c4[rem_c4_2, 1:5, drop = FALSE], 2L, log_step = log_r4)
                      r_hit <- need_c4[rem_c4_2]
                      lm_p_best[r_hit] <- pmax(lm_p_best[r_hit], pr_c4_2$lm)
                      if (any(pr_c4_2$ok)) {
                        iv <- r_hit[pr_c4_2$ok]
                        lm_est[iv] <- pr_c4_2$lm[pr_c4_2$ok]
                        settled[iv] <- TRUE
                      }
                    }
                    rem_c4_3 <- ok_4[!settled[r4_idx] &
                                       apply(is.finite(g_c4[ok_4, 1:7, drop = FALSE]), 1L, all)]
                    if (length(rem_c4_3)) {
                      pr_c4_3 <- fit_prony_order(g_c4[rem_c4_3, 1:7, drop = FALSE], 3L, log_step = log_r4)
                      r_hit <- need_c4[rem_c4_3]
                      lm_p_best[r_hit] <- pmax(lm_p_best[r_hit], pr_c4_3$lm)
                      if (any(pr_c4_3$ok)) {
                        iv <- r_hit[pr_c4_3$ok]
                        lm_est[iv] <- pr_c4_3$lm[pr_c4_3$ok]
                        settled[iv] <- TRUE
                      }
                    }
                    rem_c4_4 <- ok_4[!settled[r4_idx] &
                                       apply(is.finite(g_c4[ok_4, 1:7, drop = FALSE]), 1L, all) &
                                       (ws_w[ia[r4_idx]] > 4 * 2 * 4^8 * du_w[ia[r4_idx]])]
                    if (length(rem_c4_4)) {
                      r_hit <- need_c4[rem_c4_4]
                      ia_c44 <- ia[r_hit]
                      mults_c44 <- c(2 * 4^7, 2 * 4^8)
                      zs_c44 <- ev_w[ia_c44] + sgn * outer(du_w[ia_c44], mults_c44, function(u, k) k * u)
                      dds_c44 <- abs(zs_c44 - ev_w[ia_c44])
                      f_c44 <- matrix(kernel(rep(rw[ia_c44], times = 2L), as.numeric(zs_c44)),
                                      nrow = length(r_hit), ncol = 2L)
                      g_c44 <- cbind(g_c4[rem_c4_4, 1:7, drop = FALSE], f_c44 + log(dds_c44))
                      fin_c44 <- apply(is.finite(g_c44), 1L, all)
                      if (any(fin_c44)) {
                        fi <- which(fin_c44)
                        pr_c4_4 <- fit_prony_order(g_c44[fi, , drop = FALSE], 4L, log_step = log_r4)
                        rh4 <- r_hit[fi]
                        lm_p_best[rh4] <- pmax(lm_p_best[rh4], pr_c4_4$lm)
                        if (any(pr_c4_4$ok)) {
                          iv <- rh4[pr_c4_4$ok]
                          lm_est[iv] <- pr_c4_4$lm[pr_c4_4$ok]
                          settled[iv] <- TRUE
                        }
                      }
                    }
                  }
                }
              }
              # Conservative floor only when orders 1..4 fail held-out validation on both ladders.
              un <- which(!settled)
              if (length(un)) {
                lm_floor <- g0v[un] - 0.01 * log(2) - log(0.01)
                lm_est[un] <- pmax(lm_p_best[un], lm_floor)
              }
              out_lm[lw[ia]] <- lm_est
            }
          }
        }
        # Narrow-support fallback when full support is between 100 and 32,768 half-ULPs
        nar <- which(!wide_ok)
        if (length(nar)) {
          ln <- lo_ok[nar]; rn <- r_vec[ln]; ev_n <- ev_o[nar]; ws_n <- ws_o[nar]; du_n <- du_o[nar]
          d2 <- 0.25 * ws_n
          d1 <- pmax(2 * du_n, pmin(0.05 * ws_n, 0.25 * d2))
          z1 <- ev_n + sgn * d1; z2 <- ev_n + sgn * d2
          dd1 <- abs(z1 - ev_n); dd2 <- abs(z2 - ev_n)
          valid <- is.finite(z1) & is.finite(z2) & (dd1 > 0) & (dd2 > dd1) &
            (if (is_lower) z1 > ev_n & z2 < opp_vec[ln] else z1 < ev_n & z2 > opp_vec[ln])
          if (any(valid)) {
            iv <- which(valid)
            g1 <- kernel(rn[iv], z1[iv]) + log(dd1[iv])
            g2 <- kernel(rn[iv], z2[iv]) + log(dd2[iv])
            has_g1 <- is.finite(g1)
            if (any(has_g1)) {
              ig <- which(has_g1)
              alpha <- (g2[ig] - g1[ig]) / log(dd2[iv[ig]] / dd1[iv[ig]])
              bad_a <- !is.finite(alpha) | alpha <= 0.01
              if (any(bad_a)) {
                sig_bad <- bad_a & (g1[ig] - lm_r[ln[iv[ig]]] > -20)
                if (any(sig_bad)) out_lm[ln[iv[ig[sig_bad]]]] <- Inf
              }
              ok_a <- which(!bad_a)
              if (length(ok_a)) {
                ia <- ig[ok_a]; a_v <- alpha[ok_a]
                out_lm[ln[iv[ia]]] <- g1[ia] - a_v * log(dd1[iv[ia]] / du_n[iv[ia]]) - log(a_v)
              }
            }
          }
        }
        out_lm
      }
      ulp_lo <- probe_ulp_side(r, lower[r], upper[r], TRUE)
      ulp_hi <- probe_ulp_side(r, upper[r], lower[r], FALSE)
      u_top <- pmax(ulp_lo, ulp_hi)
      has_ulp <- (u_top > -Inf) & is.finite(lm_r)
      if (any(has_ulp)) {
        ulp_tot_lm <- rep(-Inf, length(r))
        inf_u <- has_ulp & !is.finite(u_top)
        if (any(inf_u)) ulp_tot_lm[inf_u] <- Inf
        fin_u <- has_ulp & is.finite(u_top)
        if (any(fin_u)) {
          ulp_tot_lm[fin_u] <- u_top[fin_u] + log(
            ifelse(is.finite(ulp_lo[fin_u]), exp(ulp_lo[fin_u] - u_top[fin_u]), 0) +
            ifelse(is.finite(ulp_hi[fin_u]), exp(ulp_hi[fin_u] - u_top[fin_u]), 0)
          )
        }
        u_rel <- ifelse(is.finite(ulp_tot_lm), exp(ulp_tot_lm - lm_r), ifelse(ulp_tot_lm > 0, Inf, 0))
        err_r <- err_r + u_rel
        ulp_fail <- !is.finite(u_rel) | u_rel >= 0.005
        if (any(ulp_fail)) {
          err_r[ulp_fail] <- pmax(err_r[ulp_fail],
                                  0.05 + ifelse(is.finite(u_rel[ulp_fail]), u_rel[ulp_fail], 0))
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

