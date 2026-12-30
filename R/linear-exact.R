# Compensated sum of coordinate products (Knuth TwoSum on wi * xi) sorted by
# canonical coordinate name when named so prior and posterior structural-atom
# projections agree identically across architectures, BLAS builds, and term
# orders.
.exact_dot_matrix <- function(M, w) {
  n <- nrow(M)
  k <- length(w)
  if (n == 0L || k == 0L) return(numeric(n))
  if (!is.null(names(w))) {
    ord <- order(names(w))
    M <- M[, ord, drop = FALSE]
    w <- w[ord]
  }
  s <- numeric(n)
  err <- numeric(n)
  for (i in seq_len(k)) {
    wi <- unname(w[i])
    if (wi == 0) next
    p <- wi * M[, i]
    t_s <- s + p
    v <- t_s - s
    es <- (s - (t_s - v)) + (p - v)
    es[!is.finite(es)] <- 0
    s <- t_s
    err <- err + es
  }
  s + err
}

.exact_dot_vec <- function(w, x) {
  if (!length(w)) return(0)
  .exact_dot_matrix(matrix(as.numeric(x), nrow = 1L), w)[1L]
}

# Exact floating-point expansion sum of products sum(ws * xs) using
# Veltkamp-Dekker TwoProd and Shewchuk Grow-Expansion + Compress. Preserves
# exact sign and leading double even under complete multi-term cancellation.
.exact_sum_prods <- function(ws, xs) {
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
  ws <- as.double(ws)
  xs <- as.double(xs)
  for (i in seq_along(ws)) {
    wi <- unname(ws[i])
    xi <- unname(xs[i])
    if (wi == 0 || xi == 0) next
    p <- wi * xi
    if (!is.finite(p)) .ordinate_error("Exact inner product overflowed double precision.")
    cw <- split_c * wi
    cx <- split_c * xi
    if (!is.finite(cw) || !is.finite(cx)) {
      .ordinate_error("Exact inner product split overflowed double precision.")
    }
    wh <- cw - (cw - wi)
    wl <- wi - wh
    xh <- cx - (cx - xi)
    xl <- xi - xh
    ep <- ((wh * xh - p) + wh * xl + wl * xh) + wl * xl
    if (!is.finite(ep)) {
      .ordinate_error("Exact inner product split overflowed double precision.")
    }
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
  res <- e[length(e)]
  if (!is.finite(res)) .ordinate_error("Exact inner product overflowed double precision.")
  res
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
  if (identical(law$distribution, "moment") && end == law$parameters$location) {
    r <- law$parameters$order
    tau <- law$parameters$tau
    shape <- r + 0.5
    return(list(order = 2 * r + 1,
                log_c = -shape * (log(2) + log(tau)) - lgamma(shape) - ctx$log_mass))
  }
  ld <- .law_log_density(ctx, end)
  if (is.finite(ld)) return(list(order = 1, log_c = ld))
  list(order = Inf, log_c = -Inf)
}

#' @rdname bt_quadrature
#' @order 3
bt_exact_sum_prods <- function(ws, xs) {
  if (!is.numeric(ws) || !is.numeric(xs) || !is.null(dim(ws)) || !is.null(dim(xs)) ||
      length(ws) != length(xs) || any(!is.finite(ws)) || any(!is.finite(xs))) {
    .ordinate_error("Supply equal-length finite numeric vectors.")
  }
  .exact_sum_prods(ws, xs)
}

#' @rdname bt_quadrature
#' @order 4
bt_law_end_asymp <- function(law, side = c("lower", "upper")) {
  if (!inherits(law, "bt_law") || identical(law$distribution, "point")) {
    .ordinate_error("Boundary asymptotics require a continuous bt_law prior.")
  }
  side <- match.arg(side)
  .conv_end_asymp(law, .law_context(law), side)
}

