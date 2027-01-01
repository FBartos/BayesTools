# Canonical scalar prior metadata, formatting, and plot/print dispatch owned by
# BayesTools so domain packages share one source of truth for bt_law objects.

.bt_fmt_law_num <- function(x, digits = 2L) {
  vapply(x, function(v) {
    if (!is.finite(v) || v == 0) return(format(v, trim = TRUE))
    threshold <- 10^(-(digits - 1L))
    val <- if (abs(v) >= threshold) round(v, digits) else signif(v, digits)
    format(val, trim = TRUE)
  }, "")
}

# See `bt_law_info()` for the model and derivation.
.bt_law_natural_support <- function(law) {
  if (inherits(law, "bt_dirichlet")) return(c(0, 1))
  if (inherits(law, "bt_correlation")) return(c(-1, 1))
  if (inherits(law, "structured_law")) return(c(law$lower, law$upper))
  if (inherits(law, "bt_mixture")) {
    bounds <- lapply(law$laws, .bt_law_natural_support)
    return(c(min(vapply(bounds, `[[`, numeric(1), 1L)),
             max(vapply(bounds, `[[`, numeric(1), 2L))))
  }
  dist <- law$distribution
  if (identical(dist, "point")) {
    loc <- as.numeric(law$parameters$location)
    return(c(loc, loc))
  }
  reg <- .law_registry[[dist]]
  if (!is.null(reg)) return(as.numeric(reg$support(law$parameters)))
  c(-Inf, Inf)
}

# See `bt_law_info()` for the model and derivation.
.bt_law_poles <- function(law) {
  empty <- data.frame(x = numeric(0), side = character(0), kind = character(0),
                      stringsAsFactors = FALSE)
  if (!inherits(law, "bt_law")) return(empty)
  if (inherits(law, "bt_mixture")) {
    parts <- lapply(law$laws, .bt_law_poles)
    out <- do.call(rbind, parts)
    if (is.null(out) || !nrow(out)) return(empty)
    keep <- !duplicated(paste(out$x, out$side, sep = "|"))
    rownames(out) <- NULL
    return(out[keep, , drop = FALSE])
  }
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized") && identical(law$family, "horseshoe")) {
      return(data.frame(x = 0, side = "both", kind = "declared_pole", stringsAsFactors = FALSE))
    }
    return(empty)
  }
  if (inherits(law, "bt_dirichlet") || inherits(law, "bt_correlation") ||
      identical(law$distribution, "point")) {
    return(empty)
  }
  dist <- law$distribution
  p <- law$parameters
  lo <- law$lower
  hi <- law$upper
  rows <- list()
  add_pole <- function(x, side) {
    rows[[length(rows) + 1L]] <<- data.frame(x = as.numeric(x), side = side,
                                             kind = "declared_pole", stringsAsFactors = FALSE)
  }
  # Use declared endpoint asymptotics where available (order < 1 => f(x) -> Inf)
  ctx <- tryCatch(.law_context(law), error = function(e) NULL)
  if (!is.null(ctx)) {
    if (is.finite(lo)) {
      asym <- tryCatch(.conv_end_asymp(law, ctx, "lower"), error = function(e) NULL)
      if (!is.null(asym) && is.finite(asym$order) && asym$order < 1) add_pole(lo, "right")
    }
    if (is.finite(hi)) {
      asym <- tryCatch(.conv_end_asymp(law, ctx, "upper"), error = function(e) NULL)
      if (!is.null(asym) && is.finite(asym$order) && asym$order < 1) add_pole(hi, "left")
    }
  }
  if (identical(dist, "betaprime") && lo == 0 && p$alpha < 1) add_pole(0, "right")
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$x, out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Effective support and declared density poles
#'
#' Supplies prior metadata to print methods, scalar plots and `bt_transform_poles()`.
#'
#' @section Model and estimand of support bounds and one-sided divergence:
#' Distinguish natural bounds from the retained bounds of `prior()`.
#' A pole is a location and approach side on which a continuous density
#' diverges. A point probability has no such density.
#'
#' @section Derivation:
#' 1. Use the family domain for `natural_support` and the declared
#'    limits for `support`. For mixtures take the hull of the corresponding
#'    bounds. This can enclose gaps. Correlations use the ambient interval
#'    \eqn{[-1,1]} as the natural reference.
#'    The absolute bound tolerance \eqn{10^{-12}} can hide truncation
#'    in the flag and label even when substantial mass is removed.
#'    A Student law with df approximately equal to one is labeled Cauchy.
#' 2. At inward distance \eqn{d}, a density \eqn{C d^{a-1}} with
#'    \eqn{C>0} diverges for \eqn{a<1}. `.conv_end_asymp()` supplies the
#'    Gamma and Beta endpoint shapes. `.bt_law_poles()` tests beta prime
#'    separately at zero using its first shape.
#' 3. Positive mixture terms cannot cancel a pole. Collect distinct
#'    location-side pairs. A horseshoe has a two-sided pole at zero
#'    since a normal scale mixture there integrates a term proportional
#'    to \eqn{1/\lambda} near zero against a positive local scale density.
#'
#' @section What must not change:
#' Truncation can remove a pole. Mapped correlations always report an
#' empty table, even when a Fisher-mapped Cauchy diverges at both ends.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param law Prior declaration.
#' @param digits Label precision.
#' @param show_contrast Include contrast in the label.
#' @return Support, pole, family and display metadata.
#' @name bt_law_info
#' @noRd
NULL

#' Inspect, print, and plot prior laws
#'
#' Return structured metadata (family name, parameters, natural and effective
#' support, truncation status, declared density poles, and formatted labels) for
#' a `bt_law` object, and provide standard `print()`, `plot()`,
#' `lines()`, and `bt_prepare_plot()` methods.
#'
#' @param law,x,object A `bt_law` prior object.
#' @param digits Positive integer number of significant/decimal digits for formatting.
#' @param show_contrast Include the contrast prefix for scalar factor labels.
#'   Ordered and multivariate Student labels always identify their coding.
#' @param silent Logical; suppress console printing when `TRUE`.
#' @param kind Plot kind; scalar laws support `"prior"`.
#' @param n,n_points Integer evaluation grid size (at least 16); `n_points` overrides `n`.
#' @param xlim Optional numeric length-two horizontal display limits.
#' @param coverage Target central coverage in `(0, 1)` before half-IQR tail capping.
#' @param tail_iqr Positive half-IQR tail multiplier (default `4`, mapping Cauchy(0, 1) to `[-4, 4]`).
#' @param transform Optional monotone display transform (e.g. `"exp"`, `"log"`, `"tanh"`, `"d_to_r"`).
#' @param prior_range Optional numeric length-two source-scale evaluation window.
#' @param plot_type Graphics backend: `"base"` or `"ggplot"`.
#' @param as_data Logical; return the resolved `bt_plot_spec` without drawing.
#' @param ... Graphical arguments forwarded by `plot()` and `lines()` to
#'   [bt_draw_plot()]. Printing and plot preparation reject extra arguments.
#'
#' @details
#' Plot a scalar prior or the marginal law of a centered Student factor.
#' Unbound Dirichlet and other structured priors without a marginal
#' `factor_law` raise `BayesTools_plot_method`.
#'
#' @returns `bt_law_info()` returns a list with `distribution`, `family_label`,
#' `parameters`, `natural_support`, effective `support`, `truncated`,
#' `is_point`, `point_location`, `poles`, `contrast`, `label` and
#' `short_label`. The poles data frame gives `x`, `side` and `kind`.
#' Mixtures include `components` and their probabilities in
#' `parameters$probability`. For a mixture `is_point` indicates that all
#' components are points, which can have different locations. Structured
#' declarations describe the allocation or shared scale in the label.
#' `print()` returns the law invisibly. [bt_prepare_plot()] and the plotting
#' methods with `as_data = TRUE` return a resolved `bt_plot_spec`.
#' With base graphics, `plot()` and `lines()` draw and return the specification
#' invisibly. With ggplot2, `plot()` returns a plot and `lines()` an overlay.
#' @rdname bt_law_info
#' @order 1
bt_law_info <- function(law, digits = 2L, show_contrast = TRUE) {
  if (!inherits(law, "bt_law")) {
    .law_error("Supply a prior law created by prior(), prior_factor(), prior_ordered(), prior_regularized(), or bt_mixture().")
  }
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) || digits < 1 || digits != floor(digits)) {
    .law_error("Use a positive integer for 'digits'.")
  }
  digits <- as.integer(digits)
  num <- function(x) .bt_fmt_law_num(x, digits)

  if (inherits(law, "bt_mixture")) {
    sub_info <- lapply(law$laws, bt_law_info, digits = digits, show_contrast = show_contrast)
    nat <- .bt_law_natural_support(law)
    sup <- c(min(vapply(sub_info, function(s) s$support[1L], numeric(1))),
             max(vapply(sub_info, function(s) s$support[2L], numeric(1))))
    lbl <- paste(vapply(sub_info, `[[`, character(1), "label"), collapse = " / ")
    return(list(
      distribution = "mixture",
      family_label = "Mixture",
      parameters = list(probability = law$probability),
      natural_support = nat,
      support = sup,
      truncated = any(vapply(sub_info, `[[`, logical(1), "truncated")),
      is_point = all(vapply(sub_info, `[[`, logical(1), "is_point")),
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = lbl,
      components = sub_info
    ))
  }

  if (inherits(law, "bt_correlation")) {
    base_info <- bt_law_info(law$parameters$base, digits = digits, show_contrast = FALSE)
    lbl <- paste(law$parameters$link, base_info$label)
    return(list(
      distribution = law$distribution,
      family_label = "Correlation",
      parameters = list(link = law$parameters$link),
      natural_support = c(-1, 1),
      support = c(law$lower, law$upper),
      truncated = isTRUE(law$lower > -1 + 1e-12 || law$upper < 1 - 1e-12),
      is_point = base_info$is_point,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = lbl
    ))
  }

  if (inherits(law, "bt_dirichlet")) {
    lbl <- paste0("Dirichlet(", paste(num(law$parameters$alpha), collapse = ", "), ")")
    return(list(
      distribution = "dirichlet",
      family_label = "Dirichlet",
      parameters = law$parameters,
      natural_support = c(0, 1),
      support = c(0, 1),
      truncated = FALSE,
      is_point = FALSE,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = NULL,
      label = lbl,
      short_label = lbl
    ))
  }

  if (inherits(law, "structured_law")) {
    if (inherits(law, "budget_law")) {
      whole <- bt_law_info(law$budget$total, digits = digits, show_contrast = FALSE)$label
      lbl <- if (law$part == "(R2)") {
        paste("share", bt_law_info(law$budget$share, digits = digits, show_contrast = FALSE)$label, "of the included terms")
      } else if (law$part == "(total)") paste("total", whole, "without the shares of excluded terms")
      else paste(if (law$part == law$budget$id) "residual of" else "R2 share of", "total", whole)
      short <- if (law$part == law$budget$id) "R2 residual" else if (law$part == "(total)") "R2 total" else "R2 share"
    } else if (identical(law$distribution, "ordered")) {
      describe <- function(shares) {
        if (is.null(shares)) return("flat Dirichlet")
        if (is.numeric(shares)) return(paste("fixed shares", paste(num(shares), collapse = ", ")))
        paste0("Dirichlet(", paste(num(shares$alpha), collapse = ", "), ")")
      }
      alloc <- if (is.list(law$allocation) && !identical(names(law$allocation), "alpha")) {
        paste(names(law$allocation), vapply(law$allocation, describe, ""), collapse = " ")
      } else describe(law$allocation)
      total_lbl <- bt_law_info(law$total, digits = digits, show_contrast = FALSE)$label
      lbl <- paste(law$contrast, "total", total_lbl, alloc)
      short <- "Ordered"
    } else if (!is.null(law$factor_law)) {
      lbl <- paste(law$contrast, "multivariate", bt_law_info(law$factor_law, digits = digits, show_contrast = FALSE)$label)
      short <- law$family
    } else if (law$family == "g") {
      lbl <- paste("shared g", if (is.numeric(law$g)) num(law$g) else bt_law_info(law$g, digits = digits, show_contrast = FALSE)$label)
      if (law$multiplier != 1) lbl <- paste(lbl, "coefficient multiplier", num(law$multiplier))
      short <- "g"
    } else {
      sc <- if (is.numeric(law$scale)) num(law$scale) else bt_law_info(law$scale, digits = digits, show_contrast = FALSE)$label
      if (!is.null(law$multiplier) && law$multiplier != 1) {
        sc <- paste(sc, "coefficient multiplier", num(law$multiplier))
      }
      slab <- if (!is.null(law$slab_scale)) {
        paste("slab scale", num(law$slab_scale), "df", num(law$slab_df))
      } else ""
      lbl <- trimws(paste(law$family, "global scale", sc, slab))
      short <- law$family
    }
    return(list(
      distribution = law$distribution,
      family_label = short,
      parameters = list(),
      natural_support = c(law$lower, law$upper),
      support = c(law$lower, law$upper),
      truncated = FALSE,
      is_point = FALSE,
      point_location = NULL,
      poles = .bt_law_poles(law),
      contrast = law$contrast,
      label = lbl,
      short_label = short
    ))
  }

  dist <- law$distribution
  params <- law$parameters
  improper <- .law_improper(law)
  if (identical(dist, "t") && isTRUE(all.equal(params$df, 1))) {
    dist <- "cauchy"
    params <- params[setdiff(names(params), "df")]
  }
  family_label <- switch(dist,
    point = "Spike", normal = "Normal", t = "Student-t",
    cauchy = "Cauchy", laplace = "Laplace", lognormal = "Lognormal",
    gamma = "Gamma", invgamma = "InvGamma", exponential = , exp = "Exponential",
    beta = "Beta", uniform = "Uniform", moment = "Moment",
    invmoment = "InvMoment", invchi = "InvChi", betaprime = "BetaPrime",
    flat = "Flat", reciprocal = "Jeffreys(scale)", gammashape = "Jeffreys(gamma shape)", dist
  )
  short_family <- switch(dist,
    exponential = , exp = "Exp", moment = "MOM", invmoment = "iMOM", family_label
  )
  nat <- .bt_law_natural_support(law)
  sup <- c(as.numeric(law$lower), as.numeric(law$upper))
  is_pt <- identical(law$distribution, "point")
  truncated <- FALSE
  if (!is_pt && length(sup) == 2L && !anyNA(sup) && length(nat) == 2L && !anyNA(nat)) {
    lo_diff <- !identical(sup[1L], nat[1L]) &&
      !(is.finite(sup[1L]) && is.finite(nat[1L]) && abs(sup[1L] - nat[1L]) <= 1e-12)
    hi_diff <- !identical(sup[2L], nat[2L]) &&
      !(is.finite(sup[2L]) && is.finite(nat[2L]) && abs(sup[2L] - nat[2L]) <= 1e-12)
    truncated <- lo_diff || hi_diff
  }
  prefix <- if (!isTRUE(show_contrast) || is.null(law$contrast)) "" else switch(law$contrast,
    meandif = "mean difference contrast: m",
    orthonormal = "orthonormal contrast: m",
    paste0(law$contrast, " contrast: ")
  )
  bounds_txt <- if (truncated) paste0("[", num(sup[1L]), ", ", num(sup[2L]), "]") else ""
  if (dist %in% c("moment", "invmoment")) {
    loc <- if (is.null(params$location)) 0 else as.numeric(params$location)
    ord <- if (is.null(params$order)) 1 else as.numeric(params$order)
    tau_v <- as.numeric(params$tau)
    if (identical(dist, "moment")) {
      mode_v <- sqrt(2 * ord * tau_v)
      default_extra <- abs(loc) <= 1e-12 && abs(ord - 1) <= 1e-12
      if (default_extra) {
        param_txt <- num(mode_v)
      } else {
        parts <- c(paste0("mode = ", num(mode_v)))
        if (abs(ord - 1) > 1e-12) parts <- c(parts, paste0("order = ", num(ord)))
        if (abs(loc) > 1e-12) parts <- c(parts, paste0("location = ", num(loc)))
        param_txt <- paste(parts, collapse = ", ")
      }
    } else {
      df_v <- as.numeric(params$df)
      factor_v <- ((df_v + 1) / (2 * ord))^(1 / ord)
      mode_v <- sqrt(tau_v / factor_v)
      default_extra <- abs(loc) <= 1e-12 && abs(ord - 1) <= 1e-12
      if (default_extra) {
        param_txt <- paste(c(num(mode_v), num(df_v)), collapse = ", ")
      } else {
        parts <- c(paste0("mode = ", num(mode_v)), paste0("df = ", num(df_v)))
        if (abs(ord - 1) > 1e-12) parts <- c(parts, paste0("order = ", num(ord)))
        if (abs(loc) > 1e-12) parts <- c(parts, paste0("location = ", num(loc)))
        param_txt <- paste(parts, collapse = ", ")
      }
    }
  } else {
    param_txt <- paste(vapply(params, num, ""), collapse = ", ")
  }
  values_txt <- if (improper) "" else paste0("(", param_txt, ")", bounds_txt)
  lbl <- paste0(prefix, family_label, values_txt)
  list(
    distribution = dist,
    family_label = family_label,
    parameters = params,
    params_text = param_txt,
    natural_support = nat,
    support = sup,
    truncated = truncated,
    is_point = is_pt,
    point_location = if (is_pt) as.numeric(law$parameters$location) else NULL,
    poles = .bt_law_poles(law),
    contrast = law$contrast,
    label = lbl,
    short_label = paste0(short_family, values_txt),
    lower_text = if (truncated) num(sup[1L]) else "",
    upper_text = if (truncated) num(sup[2L]) else ""
  )
}

#' @rdname bt_law_info
#' @order 2
print.bt_law <- function(x, digits = 2L, silent = FALSE, ...) {
  if (...length()) {
    .law_error("Unsupported arguments passed to print.bt_law().")
  }
  if (!isTRUE(silent) && !isFALSE(silent)) .law_error("Supply TRUE or FALSE for 'silent'.")
  info <- bt_law_info(x, digits = digits)
  if (!silent) cat(info$label, "\n")
  invisible(x)
}

# See `bt_transform_poles()` for the model and derivation.
.bt_component_open_limit <- function(law, side_src, transform) {
  # Determine analytic limiting density at an infinite source boundary
  # (side_src = "lower" => x -> -Inf, "upper" => x -> +Inf) mapped by transform
  # to a finite target boundary. Returns "pole", "zero", or "finite".
  # Derived strictly from declared distribution family + parameters + transform.
  if (!inherits(law, "bt_law") || inherits(law, "bt_mixture")) return("unknown")
  dist <- law$distribution
  p <- law$parameters
  t_key <- tolower(as.character(transform)[1L])

  # Exponential rate of Jacobian |dx/dy| as |x| -> Inf:
  #   exp (x -> -Inf):       |dx/dy| = exp(|x|)                (exp_rate = 1)
  #   d_to_or (x -> -Inf):   |dx/dy| ~ exp(pi/sqrt(3) * |x|)   (exp_rate = pi / sqrt(3))
  #   tanh / z_to_r (|x|->): |dx/dy| ~ exp(2|x|)/4             (exp_rate = 2)
  #   inv_logit / plogis:    |dx/dy| ~ exp(|x|)                (exp_rate = 1)
  #   d_to_r (|x| -> Inf):   |dx/dy| ~ |x|^3 / 4               (poly_deg = 3, exp_rate = 0)
  exp_rate <- switch(t_key,
    exp = 1,
    d_to_or = pi / sqrt(3),
    tanh = , z_to_r = 2,
    inv_logit = , plogis = 1,
    0
  )
  poly_deg <- if (identical(t_key, "d_to_r")) 3 else 0

  if (exp_rate == 0 && poly_deg == 0) return("unknown")

  if (dist %in% c("normal", "moment")) return("zero")
  if (identical(dist, "cauchy")) return("pole")
  if (identical(dist, "t") || identical(dist, "invmoment") ||
      (identical(dist, "invchi") && identical(side_src, "upper"))) {
    df <- as.numeric(p$df)
    if (!is.finite(df)) return("zero")
    if (exp_rate > 0) return("pole")
    if (df < 2 - 1e-12) return("pole")
    if (abs(df - 2) <= 1e-12) return("finite")
    return("zero")
  }
  if (identical(dist, "laplace")) {
    rate <- 1 / as.numeric(p$scale)
    if (exp_rate > 0) {
      if (rate < exp_rate - 1e-12) return("pole")
      if (abs(rate - exp_rate) <= 1e-12) return("finite")
      return("zero")
    }
    return("zero")
  }
  if (identical(dist, "exponential") && identical(side_src, "upper")) {
    rate <- as.numeric(p$rate)
    if (exp_rate > 0) {
      if (rate < exp_rate - 1e-12) return("pole")
      if (abs(rate - exp_rate) <= 1e-12) return("finite")
      return("zero")
    }
    return("zero")
  }
  if (identical(dist, "gamma") && identical(side_src, "upper")) {
    shape <- as.numeric(p$shape)
    rate <- as.numeric(p$rate)
    if (exp_rate > 0) {
      if (rate < exp_rate - 1e-12) return("pole")
      if (abs(rate - exp_rate) <= 1e-12) {
        if (shape > 1 + 1e-12) return("pole")
        if (abs(shape - 1) <= 1e-12) return("finite")
        return("zero")
      }
      return("zero")
    }
    return("zero")
  }
  if (identical(dist, "invgamma") && identical(side_src, "upper")) {
    shape <- as.numeric(p$shape)
    if (exp_rate > 0) return("pole")
    if (shape < 2 - 1e-12) return("pole")
    if (abs(shape - 2) <= 1e-12) return("finite")
    return("zero")
  }
  if (identical(dist, "lognormal") && identical(side_src, "upper")) {
    if (exp_rate > 0) return("pole")
    return("zero")
  }
  "unknown"
}

# See `bt_transform_poles()` for the model and derivation.
.bt_transform_poles <- function(cont, transform, out_cont_support, tr_info) {
  empty <- data.frame(x = numeric(0), side = character(0), kind = character(0),
                      stringsAsFactors = FALSE)
  t_key <- tolower(as.character(transform)[1L])
  rows <- list()
  add_p <- function(x, side) {
    rows[[length(rows) + 1L]] <<- data.frame(x = as.numeric(x), side = side,
                                             kind = "declared_pole", stringsAsFactors = FALSE)
  }

  for (c in cont) {
    law <- c$law
    c_info <- bt_law_info(law)
    c_sup <- c_info$support

    # 1. Map finite source poles through transform, accounting for Jacobian order changes
    src_poles <- c_info$poles
    if (is.data.frame(src_poles) && nrow(src_poles)) {
      for (k in seq_len(nrow(src_poles))) {
        px <- src_poles$x[k]
        ps <- src_poles$side[k]
        if (identical(t_key, "sqrt") && abs(px) <= 1e-12) {
          dist <- law$distribution
          p <- law$parameters
          still_pole <- switch(dist,
            gamma = !is.null(p$shape) && p$shape < 0.5 - 1e-12,
            beta = !is.null(p$alpha) && p$alpha < 0.5 - 1e-12,
            FALSE
          )
          if (!still_pole) next
        }
        px_t <- .bt_transform_eval(px, transform)$y
        if (!is.finite(px_t)) next
        out_side <- if (isTRUE(tr_info$increasing) || ps == "both") ps else if (ps == "right") "left" else "right"
        add_p(px_t, out_side)
      }
    }

    # 2. Open infinite source boundaries mapped to finite target endpoints
    if (is.infinite(c_sup[1L]) && c_sup[1L] < 0) {
      lim <- .bt_component_open_limit(law, "lower", transform)
      if (identical(lim, "pole")) {
        end_y <- if (isTRUE(tr_info$increasing)) out_cont_support[1L] else out_cont_support[2L]
        end_side <- if (isTRUE(tr_info$increasing)) "right" else "left"
        if (is.finite(end_y)) add_p(end_y, end_side)
      }
    }
    if (is.infinite(c_sup[2L]) && c_sup[2L] > 0) {
      lim <- .bt_component_open_limit(law, "upper", transform)
      if (identical(lim, "pole")) {
        end_y <- if (isTRUE(tr_info$increasing)) out_cont_support[2L] else out_cont_support[1L]
        end_side <- if (isTRUE(tr_info$increasing)) "left" else "right"
        if (is.finite(end_y)) add_p(end_y, end_side)
      }
    }
  }

  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(round(out$x, 12), out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' One-sided poles after a monotone transformation
#'
#' Determines where the prior display needs special endpoint handling.
#'
#' @section Model and estimand of a singularity of the transformed density:
#' For a continuous component with density \eqn{f}, examine the one-sided
#' limit of \eqn{f(x)/|g'(x)|} as \eqn{g(x)} approaches a finite boundary.
#' A positive mixture diverges if any positive-weight term diverges.
#'
#' @section Derivation:
#' 1. A finite nonzero derivative preserves a pole. Reverse its side for
#'    decreasing maps. For square root at zero, \eqn{x=y^2} gives
#'    \deqn{2y f(y^2)\sim 2C y^{2a-1}\quad\text{if}\quad f(x)\sim Cx^{a-1}.}
#'    Thus Gamma, Beta and beta prime retain a pole for \eqn{a<1/2}.
#' 2. At an infinite source endpoint `.bt_component_open_limit()` uses
#'    `exp_rate` \eqn{c} of the inverse Jacobian from `bt_transform_support()`.
#'    This is one for exp at the lower end and logistic at either end,
#'    \eqn{\pi/\sqrt3} for `d_to_or` at the lower end and two for tanh.
#'    A source tail \eqn{C|x|^b e^{-\lambda|x|}} becomes proportional to
#'    \eqn{|x|^b e^{(c-\lambda)|x|}}. Compare the rates, then the power
#'    for a tie. Gamma has \eqn{b=a-1}, Laplace and exponential have zero.
#' 3. Normal and moment tails dominate any such Jacobian. Power tails
#'    and the lognormal instead give poles for \eqn{c>0}. For `d_to_r`
#'    the Jacobian grows like \eqn{|x|^3/4}. A density with tail index
#'    \eqn{\nu} and power \eqn{-1-\nu} therefore gives order
#'    \eqn{|x|^{2-\nu}}, with a finite positive limit at two.
#' 4. `.bt_transform_poles()` collects distinct finite poles. Close an
#'    open endpoint at zero density only when every contributing infinite
#'    tail is classified as zero. Unclassified cases remain unknown.
#'
#' @section What must not change:
#' Atoms retain their mass. The classifier misses beta-prime poles at
#' zero under square root and at one for an unbounded upper tail under
#' logistic, tanh or `d_to_r` (the last when \eqn{\nu=\beta<2}).
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`, `maths/checks/scalar-laws.wl`
#'
#' @param law Scalar prior.
#' @param transform Display map.
#' @return Declared transformed poles with approach sides.
#' @name bt_transform_poles
#' @noRd
NULL

#' @rdname bt_plot_core
#' @order 8
bt_transform_poles <- function(law, transform = "identity") {
  if (!inherits(law, "bt_law")) .law_error("Supply a bt_law object.")
  if (is.null(transform) || identical(tolower(as.character(transform)[1L]), "identity")) {
    return(.bt_law_poles(law))
  }
  comps <- if (inherits(law, "bt_mixture")) {
    parts <- bt_components(list(law))
    lapply(parts, function(p) list(law = p$laws[[1L]], mass = p$probability))
  } else if (!is.null(law$factor_law)) {
    list(list(law = law$factor_law, mass = 1))
  } else {
    list(list(law = law, mass = 1))
  }
  cont <- Filter(function(c) !identical(c$law$distribution, "point"), comps)
  if (!length(cont)) {
    return(data.frame(x = numeric(0), side = character(0), kind = character(0), stringsAsFactors = FALSE))
  }
  sups <- lapply(cont, function(c) bt_law_info(c$law)$support)
  cont_support <- c(min(vapply(sups, `[[`, numeric(1), 1L)), max(vapply(sups, `[[`, numeric(1), 2L)))
  tr_info <- bt_transform_support(cont_support, transform)
  .bt_transform_poles(cont, transform, tr_info$support, tr_info)
}

# See `bt_transform_poles()` for the model and derivation.
.bt_open_endpoint_is_zero <- function(cont, target_side, transform, tr_info) {
  src_side <- if ((identical(target_side, "lower") && isTRUE(tr_info$increasing)) ||
                  (identical(target_side, "upper") && !isTRUE(tr_info$increasing))) "lower" else "upper"
  any_inf <- FALSE
  for (c in cont) {
    c_sup <- bt_law_info(c$law)$support
    is_inf_end <- if (identical(src_side, "lower")) is.infinite(c_sup[1L]) && c_sup[1L] < 0 else is.infinite(c_sup[2L]) && c_sup[2L] > 0
    if (!is_inf_end) next
    any_inf <- TRUE
    if (!identical(.bt_component_open_limit(c$law, src_side, transform), "zero")) return(FALSE)
  }
  any_inf
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Continuous and atomic parts of a prior curve
#'
#' Constructs density and spike data for scalar prior plots.
#'
#' @section Model and estimand of the displayed prior measure:
#' For a monotone display map \eqn{g} let \eqn{C} index continuous
#' components and \eqn{A} points at \eqn{m_j}. The target is the law of
#' \eqn{g(X)} with the original component probabilities \eqn{\pi_j}.
#'
#' @section Derivation:
#' 1. Resolve `bt_components()` and separate points. Sum `spike_m` at
#'    coincident locations before and after mapping. The mass at \eqn{y}
#'    is \eqn{\sum_{j\in A}\pi_j 1[g(m_j)=y]}.
#'    Automatic limits can fail for a single transformed point even
#'    when explicit display limits give the correct mass.
#' 2. On the displayed `grid` use `.bt_transform_inv()` for `x_eval`
#'    and `jac_eval`. Exponentiate `bt_log_density()` for each component.
#'    \deqn{f_Y(y)=|(g^{-1})'(y)|\sum_{j\in C}\pi_j f_j(g^{-1}(y)).}
#'    Its full integral is `expected_mass` \eqn{=\sum_{j\in C}\pi_j}.
#'    On a logit axis, rounding \eqn{p=1/(1+e^{-y})} to one makes
#'    \eqn{p(1-p)} zero, so the grid drops valid upper-tail ordinates.
#' 3. `grid_mass` sums \eqn{(y_i+y_{i+1})\Delta x_i/2} over the finite
#'    plotted ordinates and abscissae. This measures only the grid area.
#'
#' @section What must not change:
#' Preserve the continuous mass alongside the spikes. Neither cropping
#' nor a change of units justifies normalizing the visible curve to one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-plotting-core.R`, `tests/testthat/test-maths-laws.R`
#'
#' @param object Scalar law.
#' @param kind Prior display.
#' @param n,n_points Grid size.
#' @param xlim Display bounds.
#' @param coverage Central probability.
#' @param tail_iqr Tail multiplier.
#' @param transform Display map.
#' @param prior_range Source window.
#' @param ... Reserved arguments.
#' @return A display specification with curve and spike data.
#' @name bt_prepare_plot.bt_law
#' @noRd
NULL

#' @rdname bt_law_info
#' @order 5
bt_prepare_plot.bt_law <- function(object, kind = "prior", n = 1000L, xlim = NULL,
                                   coverage = 0.999, tail_iqr = 4,
                                   transform = NULL, prior_range = NULL, n_points = NULL, ...) {
  if (...length() > 0L) {
    bad <- names(list(...))
    bad_txt <- if (length(bad) && any(nzchar(bad))) paste(bad[nzchar(bad)], collapse = ", ") else "unnamed arguments"
    .model_stop(paste0("Unknown arguments for bt_prepare_plot.bt_law(): ", bad_txt), "BayesTools_plot_input")
  }
  if (!identical(kind, "prior")) {
    .model_stop("Scalar prior laws support only kind = 'prior'.", "BayesTools_plot_method")
  }
  if (inherits(object, "bt_dirichlet") ||
      (inherits(object, "structured_law") && is.null(object$factor_law))) {
    .model_stop("An unbound structured or Dirichlet prior cannot be plotted directly.",
                "BayesTools_plot_method")
  }
  if (!is.null(n_points)) n <- n_points
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 16 || n != floor(n)) {
    .model_stop("Use an integer grid size of at least 16.", "BayesTools_plot_input")
  }
  n <- as.integer(n)
  .bt_validate_range_controls(coverage, tail_iqr)
  if (!is.null(prior_range)) {
    if (!is.numeric(prior_range) || length(prior_range) != 2L || any(!is.finite(prior_range)) ||
        prior_range[1L] >= prior_range[2L]) {
      .model_stop("Supply two increasing finite limits for 'prior_range'.", "BayesTools_plot_input")
    }
  }
  has_transform <- !is.null(transform) && !identical(tolower(as.character(transform)[1L]), "identity")
  if (has_transform) {
    .bt_transform_eval(numeric(0), transform)
  }
  info <- bt_law_info(object)

  # Unpack mixture or single law into weighted components
  comps <- if (inherits(object, "bt_mixture")) {
    parts <- bt_components(list(object))
    lapply(parts, function(p) list(law = p$laws[[1L]], mass = p$probability))
  } else if (!is.null(object$factor_law)) {
    list(list(law = object$factor_law, mass = 1))
  } else {
    list(list(law = object, mass = 1))
  }

  # Separate point masses from continuous components
  spike_x <- numeric(0)
  spike_m <- numeric(0)
  cont <- list()
  for (c in comps) {
    if (identical(c$law$distribution, "point")) {
      spike_x <- c(spike_x, as.numeric(c$law$parameters$location))
      spike_m <- c(spike_m, as.numeric(c$mass))
    } else {
      cont[[length(cont) + 1L]] <- c
    }
  }

  # Continuous support vs axis support (structural atoms outside continuous bounds stay visible)
  cont_support <- if (length(cont)) {
    sups <- lapply(cont, function(c) bt_law_info(c$law)$support)
    c(min(vapply(sups, `[[`, numeric(1), 1L)), max(vapply(sups, `[[`, numeric(1), 2L)))
  } else {
    info$support
  }

  # Validate transform domain against every structural atom and the continuous support
  # before evaluation so display transforms never silently drop probability mass.
  if (has_transform) {
    t_key <- tolower(as.character(transform)[1L])
    dom <- switch(t_key,
      log = list(lo = 0, hi = Inf, open_lo = TRUE, open_hi = TRUE),
      sqrt = list(lo = 0, hi = Inf, open_lo = FALSE, open_hi = TRUE),
      atanh = , r_to_z = , r_to_d = list(lo = -1, hi = 1, open_lo = TRUE, open_hi = TRUE),
      logit = , qlogis = list(lo = 0, hi = 1, open_lo = TRUE, open_hi = TRUE),
      list(lo = -Inf, hi = Inf, open_lo = TRUE, open_hi = TRUE)
    )
    bad_atom <- length(spike_x) > 0L && any(
      (if (dom$open_lo) spike_x <= dom$lo else spike_x < dom$lo) |
      (if (dom$open_hi) spike_x >= dom$hi else spike_x > dom$hi)
    )
    bad_cont <- length(cont) > 0L && (cont_support[1L] < dom$lo - 1e-12 || cont_support[2L] > dom$hi + 1e-12)
    if (bad_atom || bad_cont) {
      .model_stop(
        paste0("Transform '", transform, "' is undefined on part of the prior support or a point-mass location."),
        "BayesTools_plot_input"
      )
    }
  }

  spikes <- NULL
  if (length(spike_x)) {
    ux <- unique(spike_x)
    um <- vapply(ux, function(v) sum(spike_m[spike_x == v]), numeric(1))
    if (has_transform) {
      ux <- .bt_transform_eval(ux, transform)$y
    }
    if (length(ux)) {
      ux_u <- unique(ux)
      um_u <- vapply(ux_u, function(v) sum(um[ux == v]), numeric(1))
      spikes <- data.frame(x = ux_u, mass = um_u, group = "prior", stringsAsFactors = FALSE)
    }
  }

  axis_support <- cont_support
  if (length(spike_x)) {
    axis_support <- c(min(axis_support[1L], min(spike_x)), max(axis_support[2L], max(spike_x)))
  }
  if (length(axis_support) != 2L || axis_support[1L] >= axis_support[2L]) {
    axis_support <- c(-Inf, Inf)
  }

  # Validate explicit xlim on the display scale early before computing automatic bounds
  if (!is.null(xlim)) {
    if (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[1L] >= xlim[2L]) {
      .model_stop("Supply two increasing finite limits for 'xlim'.", "BayesTools_plot_input")
    }
  }

  # Resolve target-scale supports, poles, and quantiles before building the curve grid
  rng_info <- bt_law_range(object, coverage = coverage, tail_iqr = tail_iqr)
  out_cont_support <- cont_support
  out_axis_support <- axis_support
  out_poles <- info$poles
  out_rng <- rng_info$limits
  out_q5 <- rng_info$quantiles
  tr_info <- if (has_transform) bt_transform_support(cont_support, transform) else list(support = cont_support, increasing = TRUE)
  if (has_transform) {
    out_cont_support <- tr_info$support
    nat_src <- if (identical(info$distribution, "uniform")) c(-Inf, Inf) else info$natural_support
    out_axis_support <- bt_transform_support(nat_src, transform)$support
    if (!is.null(spikes) && nrow(spikes)) {
      out_axis_support <- c(min(out_axis_support[1L], min(spikes$x)),
                            max(out_axis_support[2L], max(spikes$x)))
    }
    out_poles <- .bt_transform_poles(cont, transform, out_cont_support, tr_info)
    map_q5_window <- function(q5_src, sup_use) {
      if (is.null(q5_src) || length(q5_src) != 5L || any(!is.finite(q5_src[2:4]))) return(NULL)
      qt <- .bt_transform_eval(q5_src, transform)$y
      if (length(qt) != 5L) return(NULL)
      if (!isTRUE(tr_info$increasing)) qt <- rev(qt)
      if (any(!is.finite(qt[2:4]))) return(NULL)
      if (!is.finite(qt[1L])) qt[1L] <- -Inf
      if (!is.finite(qt[5L])) qt[5L] <- Inf
      win <- .bt_half_iqr_window(qt, support = sup_use, tail_iqr = tail_iqr)
      if (length(win) != 2L || any(!is.finite(win)) || win[1L] >= win[2L]) return(NULL)
      list(q5 = qt, window = win)
    }
    mapped_single <- if (!is.null(out_q5)) map_q5_window(out_q5, out_axis_support) else NULL
    out_q5 <- if (!is.null(mapped_single)) mapped_single$q5 else NULL
    if (!is.null(prior_range)) {
      pr_raw <- .bt_transform_eval(prior_range, transform)$y
      if (length(pr_raw) != 2L || any(!is.finite(pr_raw)) || pr_raw[1L] == pr_raw[2L]) {
        .model_stop(
          paste0("'prior_range' maps outside the finite range of transform '", transform, "'."),
          "BayesTools_plot_input"
        )
      }
      out_rng <- sort(pr_raw)
      out_q5 <- NULL
    } else if (!is.null(xlim)) {
      out_rng <- xlim
    } else if (!is.null(mapped_single)) {
      win_t <- mapped_single$window
      if (!is.null(spikes) && nrow(spikes)) {
        win_t <- range(c(win_t, spikes$x))
      }
      out_rng <- win_t
    } else {
      # Mixtures (or laws with nonfinite extreme quantiles): derive target-scale
      # window from each component's finite central quartiles so no component is
      # silently dropped when an outer quantile overflows.
      alpha_c <- (1 - coverage) / 2
      comp_wins <- vector("list", length(cont))
      missing_comp <- FALSE
      for (ci in seq_along(cont)) {
        c <- cont[[ci]]
        qs <- tryCatch(bt_quantile(c$law, c(alpha_c, 0.25, 0.5, 0.75, 1 - alpha_c)), error = function(e) numeric(0))
        res_c <- map_q5_window(qs, out_axis_support)
        if (!is.null(res_c)) {
          comp_wins[[ci]] <- res_c$window
        } else {
          c_lim <- tryCatch(bt_law_range(c$law, coverage = coverage, tail_iqr = tail_iqr)$limits, error = function(e) numeric(0))
          c_end <- if (length(c_lim) == 2L) sort(.bt_transform_eval(c_lim, transform)$y) else numeric(0)
          c_end <- c_end[is.finite(c_end)]
          if (length(c_end) == 2L && c_end[1L] < c_end[2L]) {
            comp_wins[[ci]] <- c_end
          } else {
            missing_comp <- TRUE
          }
        }
      }
      if (missing_comp) {
        .model_stop(
          paste0("Cannot determine finite display limits for all mixture components under transform '", transform, "'; supply explicit 'xlim'."),
          "BayesTools_plot_input"
        )
      }
      comp_wins <- Filter(Negate(is.null), comp_wins)
      if (length(comp_wins)) {
        out_rng <- range(c(unlist(comp_wins, use.names = FALSE), if (!is.null(spikes)) spikes$x))
      } else {
        end_raw <- .bt_transform_eval(rng_info$limits, transform)$y
        end_t <- sort(end_raw[is.finite(end_raw)])
        if (length(end_t) == 2L && end_t[1L] < end_t[2L]) {
          out_rng <- end_t
        } else {
          .model_stop(
            paste0("Cannot determine finite display limits under transform '", transform, "'; supply explicit 'xlim'."),
            "BayesTools_plot_input"
          )
        }
      }
    }
  } else if (!is.null(prior_range)) {
    out_rng <- prior_range
    out_q5 <- NULL
  }

  eval_xlim <- if (!is.null(xlim)) {
    xlim
  } else if (!is.null(prior_range)) {
    out_rng
  } else {
    bt_pretty_axes(out_rng, support = out_axis_support)$limits
  }

  # Component-aware grid directly on the plotted scale (inverse-mapped when transformed)
  curves <- NULL
  if (length(cont)) {
    lo <- max(eval_xlim[1L], out_cont_support[1L])
    hi <- min(eval_xlim[2L], out_cont_support[2L])
    if (lo < hi) {
      # Open boundary check: source bound was infinite (or open log domain) mapped to a finite target endpoint
      lo_is_open <- has_transform && is.finite(out_cont_support[1L]) && abs(lo - out_cont_support[1L]) <= 1e-12 * max(1, hi - lo) &&
        ((isTRUE(tr_info$increasing) && is.infinite(cont_support[1L])) ||
         (!isTRUE(tr_info$increasing) && is.infinite(cont_support[2L])))
      hi_is_open <- has_transform && is.finite(out_cont_support[2L]) && abs(hi - out_cont_support[2L]) <= 1e-12 * max(1, hi - lo) &&
        ((isTRUE(tr_info$increasing) && is.infinite(cont_support[2L])) ||
         (!isTRUE(tr_info$increasing) && is.infinite(cont_support[1L])))

      must_keep <- numeric(0)
      if (length(cont) == 1L && !has_transform) {
        c1 <- cont[[1L]]
        q_loc <- tryCatch(
          bt_quantile(c1$law, c(0.001, 0.025, 0.25, 0.5, 0.75, 0.975, 0.999)),
          error = function(e) numeric(0)
        )
        q_loc <- q_loc[is.finite(q_loc) & q_loc >= lo & q_loc <= hi]
        span_core <- if (length(q_loc) >= 2L) max(q_loc) - min(q_loc) else hi - lo
        if (span_core > 0 && span_core < 0.25 * (hi - lo)) {
          n_bg <- max(64L, as.integer(floor(0.35 * n)))
          n_q  <- max(64L, as.integer(floor(0.45 * n)))
          n_in <- max(32L, n - n_bg - n_q)
          q_dense <- tryCatch(
            bt_quantile(c1$law, seq(0.0005, 0.9995, length.out = n_q)),
            error = function(e) numeric(0)
          )
          q_dense <- q_dense[is.finite(q_dense) & q_dense >= lo & q_dense <= hi]
          pts <- list(seq(lo, hi, length.out = n_bg), q_dense, seq(min(q_loc), max(q_loc), length.out = n_in))
          grid <- sort(unique(unlist(pts, use.names = FALSE)))
          grid <- grid[grid >= lo & grid <= hi]
        } else {
          grid <- seq(lo, hi, length.out = n)
        }
      } else {
        k_c <- length(cont)
        n_base <- if (k_c == 1L) max(64L, as.integer(floor(0.35 * n))) else max(32L, as.integer(floor(n / (k_c + 1L))))
        pts <- list(seq(lo, hi, length.out = n_base))
        n_each <- max(24L, as.integer(floor((n - n_base) / k_c)))
        for (c in cont) {
          c_sup_raw <- bt_law_info(c$law)$support
          c_sup <- if (has_transform) bt_transform_support(c_sup_raw, transform)$support else c_sup_raw
          c_lo <- max(lo, c_sup[1L])
          c_hi <- min(hi, c_sup[2L])
          if (!is.finite(c_lo) || !is.finite(c_hi) || c_lo >= c_hi) next
          eps_b <- max(1e-9, 1e-6 * (c_hi - c_lo))
          b_pts <- numeric(0)
          if (is.finite(c_sup[1L]) && c_sup[1L] > lo && c_sup[1L] < hi) {
            b_pts <- c(b_pts, max(lo, c_sup[1L] - eps_b), min(hi, c_sup[1L] + eps_b))
          }
          if (is.finite(c_sup[2L]) && c_sup[2L] > lo && c_sup[2L] < hi) {
            b_pts <- c(b_pts, max(lo, c_sup[2L] - eps_b), min(hi, c_sup[2L] + eps_b))
          }
          if (length(b_pts)) {
            pts[[length(pts) + 1L]] <- b_pts
            must_keep <- c(must_keep, b_pts)
          }
          # Allocate dense source-quantile points strictly inside [c_lo, c_hi]
          # so concentrated transformed distributions (e.g. exp(Normal(-4, 0.1))
          # or tanh(Normal(4, 0.1))) are accurately resolved without wasting points
          # outside the requested window.
          n_q <- max(24L, as.integer(floor(0.6 * n_each)))
          p_lo <- 1e-5
          p_hi <- 1 - 1e-5
          if (has_transform) {
            inv_ends <- tryCatch(.bt_transform_inv(c(c_lo, c_hi), transform)$x, error = function(e) c(NA_real_, NA_real_))
            if (length(inv_ends) == 2L && all(is.finite(inv_ends))) {
              s_rng <- sort(inv_ends)
              cdf_lo <- tryCatch(bt_cdf(c$law, s_rng[1L]), error = function(e) NA_real_)
              cdf_hi <- tryCatch(bt_cdf(c$law, s_rng[2L]), error = function(e) NA_real_)
              if (is.finite(cdf_lo)) p_lo <- max(1e-5, min(1 - 1e-5, cdf_lo))
              if (is.finite(cdf_hi)) p_hi <- max(1e-5, min(1 - 1e-5, cdf_hi))
            }
          } else {
            cdf_lo <- tryCatch(bt_cdf(c$law, c_lo), error = function(e) NA_real_)
            cdf_hi <- tryCatch(bt_cdf(c$law, c_hi), error = function(e) NA_real_)
            if (is.finite(cdf_lo)) p_lo <- max(1e-5, min(1 - 1e-5, cdf_lo))
            if (is.finite(cdf_hi)) p_hi <- max(1e-5, min(1 - 1e-5, cdf_hi))
          }
          probs_q <- if (p_hi > p_lo + 1e-9) {
            sort(unique(c(
              p_lo + c(1e-4, 1e-3, 5e-3) * (p_hi - p_lo),
              seq(p_lo, p_hi, length.out = n_q),
              p_hi - c(1e-4, 1e-3, 5e-3) * (p_hi - p_lo)
            )))
          } else numeric(0)
          q_dense <- if (length(probs_q)) tryCatch(bt_quantile(c$law, probs_q), error = function(e) numeric(0)) else numeric(0)
          if (has_transform && length(q_dense)) {
            q_dense <- sort(.bt_transform_eval(q_dense, transform)$y)
          }
          q_dense <- q_dense[is.finite(q_dense) & q_dense >= c_lo & q_dense <= c_hi]
          if (length(q_dense) >= 2L) {
            w_lo <- max(c_lo, min(q_dense))
            w_hi <- min(c_hi, max(q_dense))
            n_lin <- max(12L, n_each - n_q)
            pts[[length(pts) + 1L]] <- c(
              q_dense,
              if (w_hi > w_lo) seq(w_lo, w_hi, length.out = n_lin) else numeric(0)
            )
          } else {
            pts[[length(pts) + 1L]] <- seq(c_lo, c_hi, length.out = n_each)
          }
        }
        grid <- sort(unique(unlist(pts, use.names = FALSE)))
        grid <- grid[grid >= lo & grid <= hi]
      }

      span_g <- hi - lo
      # Add fine geometric approach points near finite open transform boundaries
      # (e.g., y -> 0 for exp, y -> +/-1 for tanh/d_to_r, y -> 0/1 for inv_logit)
      # so steep drops to 0 and boundary poles are resolved accurately.
      if (lo_is_open || hi_is_open) {
        offs <- span_g * c(1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2)
        extra_pts <- numeric(0)
        if (lo_is_open) {
          grid <- grid[grid > lo + 1e-12 * span_g]
          extra_pts <- c(extra_pts, lo + offs)
        }
        if (hi_is_open) {
          grid <- grid[grid < hi - 1e-12 * span_g]
          extra_pts <- c(extra_pts, hi - offs)
        }
        extra_pts <- extra_pts[extra_pts > lo & extra_pts < hi]
        grid <- sort(unique(c(grid, extra_pts)))
      }

      # Nudge ONLY on the singular side of each pole using a local scale anchored
      # to component medians so heavy-tailed spans never skip central mass, and
      # separate essential boundary knots (Tier 1) from geometric approach knots
      # (Tier 2) so coarse n_points budgets never drop essential boundaries.
      comp_meds <- unlist(lapply(cont, function(c) {
        m <- tryCatch(bt_quantile(c$law, 0.5), error = function(e) NA_real_)
        if (!is.finite(m)) return(numeric(0))
        if (has_transform) m <- .bt_transform_eval(m, transform)$y
        m[is.finite(m) & m > lo & m < hi]
      }), use.names = FALSE)
      essential_keep <- must_keep
      refine_keep <- numeric(0)
      pole_eps <- numeric(nrow(out_poles))
      if (nrow(out_poles)) {
        for (k in seq_len(nrow(out_poles))) {
          px <- out_poles$x[k]
          ps <- out_poles$side[k]
          cand_meds <- if (identical(ps, "right")) comp_meds[comp_meds > px]
                       else if (identical(ps, "left")) comp_meds[comp_meds < px]
                       else comp_meds[comp_meds != px]
          local_scale <- if (length(cand_meds)) min(span_g, min(abs(cand_meds - px))) else span_g
          local_scale <- max(local_scale, 1e-8 * max(1, span_g))
          eps_k <- min(span_g * 1e-6, 1e-4 * local_scale)
          pole_eps[k] <- eps_k
          step_mults <- c(1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)
          steps_k <- eps_k * step_mults
          steps_k <- steps_k[steps_k < 0.25 * local_scale]
          if (!length(steps_k)) steps_k <- eps_k
          if (identical(ps, "right")) {
            hit <- which(grid >= px - 1e-12 * max(1, span_g) & grid < px + eps_k)
            sing_pts <- px + steps_k
            sing_pts <- sing_pts[sing_pts <= hi]
            fin_pts <- if (px > lo + eps_k) px - eps_k else numeric(0)
            ess_k <- c(fin_pts, if (length(sing_pts)) sing_pts[1L] else numeric(0))
            ref_k <- if (length(sing_pts) > 1L) sing_pts[-1L] else numeric(0)
            rep_pts <- c(fin_pts, sing_pts)
          } else if (identical(ps, "left")) {
            hit <- which(grid <= px + 1e-12 * max(1, span_g) & grid > px - eps_k)
            sing_pts <- px - steps_k
            sing_pts <- sing_pts[sing_pts >= lo]
            fin_pts <- if (px < hi - eps_k) px + eps_k else numeric(0)
            ess_k <- c(if (length(sing_pts)) sing_pts[1L] else numeric(0), fin_pts)
            ref_k <- if (length(sing_pts) > 1L) sing_pts[-1L] else numeric(0)
            rep_pts <- c(sing_pts, fin_pts)
          } else {
            hit <- which(abs(grid - px) < eps_k)
            sing_l <- px - steps_k; sing_l <- sing_l[sing_l >= lo]
            sing_r <- px + steps_k; sing_r <- sing_r[sing_r <= hi]
            ess_k <- c(if (length(sing_l)) sing_l[1L] else numeric(0),
                       if (length(sing_r)) sing_r[1L] else numeric(0))
            ref_k <- c(if (length(sing_l) > 1L) sing_l[-1L] else numeric(0),
                       if (length(sing_r) > 1L) sing_r[-1L] else numeric(0))
            rep_pts <- c(sing_l, sing_r)
          }
          if (length(hit) || (px >= lo && px <= hi)) {
            if (length(hit)) grid <- grid[-hit]
            grid <- sort(unique(c(grid, rep_pts)))
            essential_keep <- c(essential_keep, ess_k)
            refine_keep <- c(refine_keep, ref_k)
          }
        }
      }

      # Honor explicit n_points after open-boundary & pole refinement while
      # preserving Tier 1 essential boundary/pole knots before Tier 2 refinement.
      if (!is.null(n_points)) {
        need_lo_close <- lo_is_open && .bt_open_endpoint_is_zero(cont, "lower", transform, tr_info)
        need_hi_close <- hi_is_open && .bt_open_endpoint_is_zero(cont, "upper", transform, tr_info)
        target_n <- max(2L, n - as.integer(need_lo_close) - as.integer(need_hi_close))
        if (length(grid) < target_n) {
          pad <- seq(lo, hi, length.out = target_n + 2L)[-c(1L, target_n + 2L)]
          if (lo_is_open) pad <- pad[pad > lo + 1e-12 * span_g]
          if (hi_is_open) pad <- pad[pad < hi - 1e-12 * span_g]
          if (nrow(out_poles)) {
            for (k in seq_len(nrow(out_poles))) {
              pad <- pad[abs(pad - out_poles$x[k]) >= pole_eps[k]]
            }
          }
          grid <- sort(unique(c(grid, pad)))
        }
        if (length(grid) > target_n) {
          ess <- unique(c(grid[1L], grid[length(grid)], essential_keep[essential_keep %in% grid]))
          if (length(ess) > target_n) {
            ess_s <- sort(ess)
            keep_idx <- unique(round(seq(1, length(ess_s), length.out = target_n)))
            grid <- ess_s[keep_idx]
          } else if (length(ess) == target_n) {
            grid <- sort(ess)
          } else {
            ref <- setdiff(unique(refine_keep[refine_keep %in% grid]), ess)
            avail <- target_n - length(ess)
            # Keep at least 4 bulk slots (when available) so coarse budgets stay well-spread
            max_ref <- if (avail > 4L) min(length(ref), avail - 4L) else 0L
            kept_ref <- if (max_ref > 0L) {
              ref_s <- sort(ref)
              ref_s[unique(round(seq(1, length(ref_s), length.out = max_ref)))]
            } else numeric(0)
            kept <- unique(c(ess, kept_ref))
            pool <- setdiff(grid, kept)
            take <- target_n - length(kept)
            picked <- if (take > 0L && length(pool)) {
              pool[unique(round(seq(1, length(pool), length.out = min(length(pool), take))))]
            } else numeric(0)
            grid <- sort(unique(c(kept, picked)))
          }
        }
      }

      if (has_transform) {
        t_key_g <- tolower(as.character(transform)[1L])
        if (identical(t_key_g, "sqrt") && length(grid) && abs(grid[1L]) <= 1e-12 * max(1, span_g)) {
          grid[1L] <- max(grid[1L], 1e-8 * span_g)
        }
        inv <- .bt_transform_inv(grid, transform)
        ok_x <- is.finite(inv$x) & is.finite(inv$jac) & inv$jac > 0
        grid <- grid[ok_x]
        x_eval <- inv$x[ok_x]
        jac_eval <- inv$jac[ok_x]
      } else {
        x_eval <- grid
        jac_eval <- rep(1, length(grid))
      }

      y <- numeric(length(grid))
      for (c in cont) {
        ld <- tryCatch(bt_log_density(c$law, x_eval), error = function(e) rep(-Inf, length(x_eval)))
        val <- ifelse(is.finite(ld), exp(ld), ifelse(ld > 0, Inf, 0))
        y <- y + c$mass * val
      }
      y <- y * jac_eval
      ok <- !is.na(y)
      grid <- grid[ok]
      y <- y[ok]

      # Smoothly close open transform endpoints at (boundary, 0) ONLY when the
      # declared analytic tail limit is zero (never infer poles from sampled grids).
      if (length(grid) >= 2L && (lo_is_open || hi_is_open)) {
        if (lo_is_open && .bt_open_endpoint_is_zero(cont, "lower", transform, tr_info) &&
            grid[1L] > lo) {
          grid <- c(lo, grid)
          y <- c(0, y)
        }
        if (hi_is_open && .bt_open_endpoint_is_zero(cont, "upper", transform, tr_info) &&
            grid[length(grid)] < hi) {
          grid <- c(grid, hi)
          y <- c(y, 0)
        }
      }

      if (length(grid)) {
        curves <- data.frame(x = grid, y = y, group = "prior", stringsAsFactors = FALSE)
      }
    }
  }

  xlab_txt <- if (has_transform) paste0(info$short_label, " (", tolower(transform), ")") else info$short_label
  cont_mass_expected <- if (length(cont)) sum(vapply(cont, function(c) as.numeric(c$mass), numeric(1))) else 0
  grid_mass <- if (!is.null(curves) && nrow(curves) >= 2L) {
    ok_m <- is.finite(curves$x) & is.finite(curves$y) & curves$y >= 0
    if (sum(ok_m) >= 2L) {
      xm <- curves$x[ok_m]; ym <- curves$y[ok_m]
      sum(0.5 * (ym[-1L] + ym[-length(ym)]) * diff(xm))
    } else NA_real_
  } else NA_real_

  layers <- list()
  if (!is.null(curves)) {
    layers[[length(layers) + 1L]] <- list(
      type = "line",
      role = "prior",
      group = "prior",
      label = info$short_label,
      data = curves,
      support = out_cont_support,
      truncated = isTRUE(info$truncated),
      poles = out_poles,
      range_window = out_rng,
      quantiles = out_q5,
      quantiles_coverage = coverage,
      grid_mass = grid_mass,
      expected_mass = cont_mass_expected,
      style = list(col = "black", lty = 1L, lwd = NULL)
    )
  }
  if (!is.null(spikes)) {
    layers[[length(layers) + 1L]] <- list(
      type = "spike",
      role = "prior",
      group = "prior",
      label = info$short_label,
      data = spikes,
      support = out_axis_support,
      style = list(col = "black", lty = 1L, lwd = NULL)
    )
  }

  pure_spike <- is.null(curves) && !is.null(spikes)
  eff_xlim <- if (!is.null(xlim)) xlim else if (!is.null(prior_range)) out_rng else NULL
  spec <- bt_plot_spec(
    kind = "distribution",
    id = paste0("prior:", info$distribution),
    title = NULL,
    layers = layers,
    axes = list(
      x = list(title = xlab_txt, support = out_axis_support, limits = eff_xlim),
      y = list(title = if (pure_spike) "Probability" else "Density",
               support = if (pure_spike) c(0, 1) else c(0, Inf)),
      y2 = if (!pure_spike && !is.null(spikes)) list(title = "Probability", support = c(0, 1)) else NULL
    ),
    metadata = list(
      source = "bt_law",
      law_info = info,
      transform = if (has_transform) tolower(transform) else "identity",
      pure_spike = pure_spike,
      coverage = coverage,
      tail_iqr = tail_iqr,
      range_info = rng_info
    )
  )
  bt_resolve_layout(spec, xlim = eff_xlim, coverage = coverage, tail_iqr = tail_iqr)
}

#' @rdname bt_law_info
#' @order 3
plot.bt_law <- function(x, plot_type = "base", ..., as_data = FALSE,
                        xlim = NULL, coverage = 0.999, tail_iqr = 4, n = 1000L,
                        transform = NULL, prior_range = NULL, n_points = NULL) {
  spec <- bt_prepare_plot(x, kind = "prior", n = n, xlim = xlim,
                          coverage = coverage, tail_iqr = tail_iqr,
                          transform = transform, prior_range = prior_range,
                          n_points = n_points)
  if (isTRUE(as_data)) return(spec)
  bt_draw_plot(spec, plot_type = plot_type, ...)
}

#' @rdname bt_law_info
#' @order 4
lines.bt_law <- function(x, plot_type = "base", ..., as_data = FALSE, xlim = NULL,
                         coverage = 0.999, tail_iqr = 4, n = 1000L,
                         transform = NULL, prior_range = NULL, n_points = NULL) {
  spec <- bt_prepare_plot(x, kind = "prior", n = n, xlim = xlim,
                          coverage = coverage, tail_iqr = tail_iqr,
                          transform = transform, prior_range = prior_range,
                          n_points = n_points)
  if (isTRUE(as_data)) return(spec)
  bt_draw_plot(spec, plot_type = plot_type, ..., add = TRUE)
}
