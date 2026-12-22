# Shared native density utilities exposed across BayesTools and domain packages.
bt_reflect_kde <- function(x, eval_x, bounds = c(-Inf, Inf), bw = NULL) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x))) {
    .model_stop("Supply finite numeric draws for KDE evaluation.")
  }
  if (!is.numeric(eval_x) || anyNA(eval_x)) {
    .model_stop("Supply numeric evaluation points for KDE.")
  }
  if (!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) || bounds[1L] >= bounds[2L]) {
    .model_stop("Supply ordered lower and upper support bounds.")
  }
  if (is.null(bw)) {
    if (length(x) < 2L) {
      .model_stop("Automatic KDE bandwidth requires at least two finite draws.")
    }
    bw <- stats::bw.nrd0(x)
  }
  if (!is.numeric(bw) || length(bw) != 1L || !is.finite(bw) || bw <= 0) {
    .model_stop("Supply a positive finite KDE bandwidth.")
  }
  .Call(C_bt_reflect_kde_cpp, as.numeric(x), as.numeric(bounds[1L]), as.numeric(bounds[2L]),
        as.numeric(bw), as.numeric(eval_x))
}

bt_beta_product_log_pdf <- function(alpha, beta, u, rel_tol = 1e-10, abs_tol = 1e-14, log_scale = FALSE) {
  if (!is.numeric(alpha) || !is.numeric(beta) || !length(alpha) ||
      length(alpha) != length(beta) || any(!is.finite(alpha) | alpha <= 0) ||
      any(!is.finite(beta) | beta <= 0)) {
    .model_stop("Supply matching vectors of positive finite Beta shape parameters.")
  }
  if (!is.numeric(u) || anyNA(u)) {
    .model_stop("Supply numeric evaluation points.")
  }
  if (!is.numeric(rel_tol) || length(rel_tol) != 1L || !is.finite(rel_tol) || rel_tol <= 0 ||
      !is.numeric(abs_tol) || length(abs_tol) != 1L || !is.finite(abs_tol) || abs_tol < 0) {
    .model_stop("Supply positive finite numerical tolerances.")
  }
  if (!is.logical(log_scale) || length(log_scale) != 1L || is.na(log_scale)) {
    .model_stop("Use TRUE or FALSE for log_scale.")
  }
  .Call(C_bt_beta_product_log_pdf_cpp, as.numeric(alpha), as.numeric(beta),
        as.numeric(u), as.numeric(rel_tol), as.numeric(abs_tol), as.logical(log_scale))
}
