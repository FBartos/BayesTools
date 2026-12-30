# Keep domain dispatch in the paired packages. A bridge record contains
# all repetitions, while a scalar log evidence uses their median.
#' Report bridge estimates and compare log marginal likelihoods
#'
#' Use fitted models, completed bridge results or natural log marginal likelihoods. Compare models on the same response and reference measure.
#'
#' @param samples A BayesTools fit with an automatic or supplied joint likelihood, a domain analysis or a completed bridge.
#' @param bridge_object A completed bridge record.
#' @param x,x1,x2 Completed bridge, finite numeric log evidence or a supported domain analysis.
#'   For `post_prob()`, each element of a numeric vector represents a distinct
#'   model. A completed bridge record represents one model across repetitions. For uncertainty measures use a sampled bridge.
#' @param values Numeric vector of Bayes factor or log Bayes factor values to format.
#' @param digits Number of decimal places for printed values (integer from 0 to 50), or `NULL` (default) for adaptive linear Bayes factor formatting (3 decimals in `[1, 10)`, 2 in `[10, 100)`, 1 in `[100, 1000)`, integer in `[1000, 100000)`, reciprocal `1/m` below `1`, and 3 decimals on the log scale).
#' @param scientific Use `1.234 x 10^6` notation for linear magnitudes at least `1e5` and `1 / (1.234 x 10^6)` for nonzero linear values at most `1e-5`.
#' @param log Report or format on the natural log Bayes factor scale.
#' @param bound One entry per value. Use `">"` or `"<"` for an outward-rounded
#'   bound and `""` or `NA` for an ordinary value.
#' @param na Replacement string for missing values.
#' @param big.mark Optional thousands separator for fixed-decimal formatting.
#' @param decimal.mark Decimal separator character (defaults to `getOption("OutDec")`).
#' @param bound_provenance Optional data frame with positive numeric `num` and `den` columns recording exact rational provenance (`values = num / den`) so outward bound rounding avoids floating-point jitter.
#' @param prior_prob One nonnegative weight per model. The default assigns equal mass.
#' @param model_names Optional names in comparison order.
#' @param ... Arguments to \code{\link{bt_bridge}} for a BayesTools fit, additional models for posterior probabilities, or arguments of a domain method.
#' @param row.names Optional row names for the data frame.
#' @param optional Unused.
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @returns `bridge_sampler()` returns the sampled `bt_bridge_result`,
#' the `bridge` element of [bt_bridge()]. For an exact calculation use
#' [bt_bridge()] directly. `logml()` returns the median log evidence.
#' `bf()` and `bayes_factor()` compare the first model to the second.
#' They return a `bt_bf` with `bf` and `log` or, for repeated estimates,
#' a `bt_bf_repetitions` with an additional `bf_median_based` calculated
#' from the difference of the two median log evidences.
#' `post_prob()` normalizes prior mass times evidence across at least
#' two models. It returns a named vector or a matrix with repetitions in
#' rows and models in columns. Unusable bridge estimates raise
#' `BayesTools_marglik_unusable` when extracting or comparing evidence. Repeated comparisons pair the repetitions in order. A shorter sequence is recycled with a warning. The error measures return per-repetition estimates of the coefficient of variation, squared relative error, percentage, log evidence Monte Carlo error and overlap.
#' The fields are `cv`, `re2`, `percentage`, `mcse_logml` and `overlap`.
#' The first three are missing for Warp-III.
#'
#' `bt_format_bf()` returns formatted strings. The data frame methods
#' return `component`, `parameter` and `value` columns.
#' For repeated estimates, the individual values precede the median-based
#' comparison, minimum, maximum and interquartile range.
#'
#' @examples
#' post_prob(-10001,-10000,model_names=c("first","second"))
#' bf(-8,-10,log=TRUE)
#' @rdname evidence
#' @order 1
bridge_sampler <- function(samples, ...) UseMethod("bridge_sampler")
#' @rdname evidence
#' @order 5
logml <- function(x, ...) UseMethod("logml")
#' @rdname evidence
#' @order 2
bf <- function(x1, x2, log = FALSE, ...) UseMethod("bf")
#' @rdname evidence
#' @order 3
bayes_factor <- function(x1, x2, log = FALSE, ...) UseMethod("bayes_factor")
#' @rdname evidence
#' @order 4
post_prob <- function(x, ..., prior_prob = NULL, model_names = NULL) UseMethod("post_prob")
#' @rdname evidence
#' @order 6
error_measures <- function(bridge_object, ...) UseMethod("error_measures")

#' @rdname evidence
#' @order 13
bridge_sampler.bt_fit <- function(samples, ...) {
  result <- bt_bridge(samples, ...)
  if (is.null(result$bridge)) .bridge_error("A fixed model has no sampled bridge. Use bt_bridge() for its exact evidence.")
  result$bridge
}

#' @rdname evidence
#' @order 14
bridge_sampler.bt_bridge_result <- function(samples, ...) {
  if (...length()) .bridge_error("A completed bridge cannot take new settings.")
  samples
}

.log_values <- function(x) {
  if (inherits(x, "bt_bridge_result")) {
    unconverged <- is.logical(x$converged) && any(!x$converged)
    unusable <- is.logical(x$usable_evidence) && any(!x$usable_evidence)
    if (unconverged || unusable) {
      reason <- if (unconverged) {
        "The bridge estimate did not converge. Inspect bridge_sampler() diagnostics or increase 'maxiter'."
      } else {
        "The bridge estimate failed sampling adequacy checks. Inspect bridge_sampler() diagnostics or refit."
      }
      stop(errorCondition(
        reason,
        class = c(if (unconverged) "BayesTools_marglik_unconverged", "BayesTools_marglik_unusable",
                  "bt_bridge_error", "bt_error"),
        call = NULL))
    }
    x <- x$logml
  }
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x))) {
    .bridge_error("Use finite log marginal likelihoods or completed bridges.")
  }
  as.numeric(x)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Scalar log evidence across repetitions
#'
#' Reduces one model's estimates for `bf.bt_bridge_result()`.
#'
#' @section Model and estimand of repeated log evidence:
#' With marginal likelihood \eqn{Z=\int p(y\mid x)\pi(x)\,dx}, each
#' proposal set yields one estimate \eqn{b_r} of \eqn{\log Z} using the
#' same held-out posterior. The scalar estimate is their median.
#'
#' @section Derivation:
#' 1. `.log_values()` checks all repetitions. Sort their logs and take the
#'    middle value or the arithmetic mean of the two middle logs.
#'
#' @section What must not change:
#' Do not discard failed repetitions. The repeated estimates share posterior draws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-evidence-api.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x Bridge record or vector of natural log evidences.
#' @param ... No extra arguments.
#' @return One median on the log scale.
#' @name logml.bt_bridge_result
#' @noRd
NULL

#' @rdname evidence
#' @order 15
logml.bt_bridge_result <- function(x, ...) {
  if (...length()) .bridge_error("Unexpected arguments to logml().")
  stats::median(.log_values(x))
}
#' @rdname evidence
#' @order 16
logml.numeric <- logml.bt_bridge_result

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Precision of individual bridge estimates
#'
#' Collects the per-repetition diagnostics of `.bridge_solve()`.
#'
#' @section Model and estimand of relative squared error:
#' For evidence \eqn{Z} and estimate \eqn{\widehat Z}, the relative mean
#' squared error is \eqn{E[(\widehat Z/Z-1)^2]} under repeated sampling
#' with a fixed proposal law.
#'
#' @section Derivation:
#' 1. Ignoring squared relative bias gives \eqn{\mathrm{Var}(\widehat Z)/Z^2}.
#'    Estimate it by `re2` \eqn{=\mathrm{cv}^2} using the first-order
#'    log error. Retain the percentage, log error and overlap unchanged.
#'
#' @section What must not change:
#' No pooling across repetitions. Warp-III has no reported relative measures.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-t7.R`
#' * `tests/testthat/test-bridge-native.R`
#'
#' @param x Completed bridge record.
#' @return Vectors of estimates in repetition order.
#' @name bt_bridge_error_measures
#' @noRd
NULL

#' @rdname evidence
#' @order 7
bt_bridge_error_measures <- function(x) {
  if (!inherits(x,"bt_bridge_result")) .bridge_error("Use a completed bridge record.")
  list(cv=x$cv, re2=x$cv^2, percentage=x$percentage, mcse_logml=x$mcse_logml, overlap=x$overlap)
}

# See `bt_bridge_error_measures()` for the model and derivation.
#' @rdname evidence
#' @order 12
error_measures.bt_bridge_result <- function(bridge_object, ...) {
  if (...length()) .bridge_error("Unexpected arguments to error_measures().")
  bt_bridge_error_measures(bridge_object)
}

#' @rdname evidence
#' @order 9
print.bt_bridge_result <- function(x, digits = NULL, ...) {
  dots <- list(...)
  if (is.null(dots$row.names)) dots$row.names <- FALSE
  tab <- x$diagnostics
  if (!is.null(digits)) {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits != floor(digits) || digits < 0 || digits > 50) {
      .bridge_error("Supply an integer digits count between 0 and 50.")
    }
    digits <- as.integer(digits)
    na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
    for (j in seq_along(tab)) {
      v <- tab[[j]]
      if (is.numeric(v) && !is.integer(v)) {
        vr <- ifelse(is.na(v) | !is.finite(v) | abs(v) >= 1e15, v, round(v, digits))
        vr[!is.na(vr) & vr == 0] <- 0
        tab[[j]] <- ifelse(is.na(v), na_str, formatC(vr, format = "f", digits = digits))
      }
    }
    if (is.null(dots$quote)) dots$quote <- FALSE
    if (is.null(dots$right)) dots$right <- TRUE
  }
  do.call(print, c(list(tab), dots))
  invisible(x)
}

# See `bf.bt_bridge_result()` for the model and derivation.
.evidence_rows <- function(inputs) {
  improper <- lapply(inputs, function(x) if (inherits(x, "bt_bridge_result")) x$improper_priors)
  # The units of flat priors can differ by rounding errors.
  if (!all(vapply(improper, function(own) isTRUE(all.equal(own, improper[[1L]], tolerance = 1e-10)), NA))) {
    differ <- setdiff(unlist(lapply(improper, names)), Reduce(intersect, lapply(improper, names)))
    stop(errorCondition(
      paste0("The models have different improper priors", if (length(differ)) paste0(" (of ", paste0("'", differ, "'", collapse = ", "), ")"),
             ". Their marginal likelihoods differ by an arbitrary constant. Use proper priors to compare them."),
      class = c("BayesTools_improper_prior_mismatch", "BayesTools_prior_improper", "bt_bridge_error", "bt_error"), call = NULL))
  }
  values <- lapply(inputs,.log_values)
  n <- max(lengths(values))
  if (any(lengths(values)!=n)) warning("Shorter marginal likelihood sets are recycled.",call.=FALSE)
  matrix(unlist(lapply(values,rep_len,length.out=n),use.names=FALSE),nrow=n)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Bayes factors from paired evidence estimates
#'
#' Compares two models for `bf()` and `bayes_factor()`.
#'
#' @section Model and estimand of the Bayes factor:
#' For the same observations and measure, model \eqn{j} has marginal
#' likelihood \eqn{Z_j=\int p(y\mid x_j,M_j)\pi_j(x_j)\,dx_j}.
#' The evidence ratio in favor of the first model is \eqn{Z_1/Z_2}.
#'
#' @section Derivation:
#' 1. `.evidence_rows()` checks for matching improper factors and pairs
#'    log estimates in order. Recycle the shorter sequence with a warning.
#' 2. With entries \eqn{b_{rj}} in `rows`, the log ratio is
#'    \eqn{b_{r1}-b_{r2}}. Exponentiate for a linear ratio.
#' 3. For `bf_median_based` subtract the two original log medians computed
#'    by `logml.bt_bridge_result()`, then apply the same reporting scale.
#'
#' @section What must not change:
#' Prior odds do not enter. Taking a median after pairing can give another value.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-evidence-api.R`
#' * `tests/testthat/test-jeffreys.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x1,x2 Bridge records or numeric log estimates in numerator, denominator order.
#' @param log Whether to return natural logarithms.
#' @param ... No extra arguments.
#' @return A Bayes factor or paired factors with a median-based comparison.
#' @name bf.bt_bridge_result
#' @noRd
NULL

#' @rdname evidence
#' @order 17
bf.bt_bridge_result <- function(x1, x2, log = FALSE, ...) {
  if (...length() || (!isTRUE(log) && !isFALSE(log))) .bridge_error("Only log = TRUE or FALSE is supported.")
  rows <- .evidence_rows(list(x1,x2))
  report <- if (log) identity else exp
  value <- report(rows[,1]-rows[,2])
  if (length(value)==1L) return(structure(list(bf=value,log=log),class=c("bt_bf","bf_default")))
  structure(list(bf=value,bf_median_based=report(logml(x1)-logml(x2)),log=log),class=c("bt_bf_repetitions","bf_bridge_list"))
}
#' @rdname evidence
#' @order 18
bf.numeric <- bf.bt_bridge_result
#' @rdname evidence
#' @order 19
bayes_factor.bt_bridge_result <- bf.bt_bridge_result
#' @rdname evidence
#' @order 20
bayes_factor.numeric <- bf.bt_bridge_result

.bt_bf_print_dots <- function(dots) {
  if (!length(dots)) return(list())
  keys <- names(dots)
  if (is.null(keys) || any(!nzchar(keys))) .bt_table_error("Supply print options by name.")
  if (anyDuplicated(keys)) .bt_table_error("Specify each print option once.")
  allowed <- c("quote", "right", "row.names", "max", "na.print",
               "width", "print.gap", "zero.print", "big.mark", "decimal.mark")
  out <- list()
  for (i in seq_along(keys)) {
    m <- pmatch(keys[i], allowed)
    if (is.na(m)) .bt_table_error(paste0("Unsupported print argument '", keys[i], "'."))
    canon <- allowed[m]
    if (canon %in% names(out)) .bt_table_error(paste0("Specify '", canon, "' once."))
    out[[canon]] <- dots[[i]]
  }
  out
}

.bt_bf_round_dir <- function(x, d, dir = c("round", "floor", "ceil")) {
  dir <- match.arg(dir)
  if (dir == "round") {
    return(if (abs(x) < 1e15) round(x, d) else x)
  }
  scale <- 10^d
  y <- x * scale
  if (!is.finite(y) || abs(y) >= 1e15) return(x)
  # Guard against pure IEEE-754 ULP jitter (e.g. exp(log(14000)) = 13999.999999999998)
  # without ever snapping genuine nearby endpoints (e.g. 14999.9).
  eps <- 1e-12 * max(1, abs(y))
  if (dir == "floor") {
    floor(y + eps) / scale
  } else {
    ceiling(y - eps) / scale
  }
}

.bt_bf_tier <- function(m_val, scientific = TRUE) {
  if (scientific && m_val >= 1e5) return("sci")
  if (m_val >= 1000) return(0L)
  if (m_val >= 100)  return(1L)
  if (m_val >= 10)   return(2L)
  3L
}

.bt_bf_format_sci <- function(log10_m, digits, dir, decimal.mark) {
  expo <- floor(log10_m + 1e-15)
  mant_raw <- 10^(log10_m - expo)
  mant <- .bt_bf_round_dir(mant_raw, digits, dir)
  if (mant >= 10 - 1e-12 * 10^(-digits)) {
    expo <- expo + 1
    mant <- .bt_bf_round_dir(10^(log10_m - expo), digits, dir)
    if (mant < 1) mant <- 1
  }
  if (mant < 1 && dir == "floor") {
    expo <- expo - 1
    mant <- .bt_bf_round_dir(10^(log10_m - expo), digits, dir)
  }
  s_mant <- formatC(mant, format = "f", digits = digits, decimal.mark = decimal.mark)
  paste0(s_mant, " x 10^", as.integer(expo))
}

#' @rdname evidence
#' @order 8
bt_format_bf <- function(values, digits = NULL, scientific = TRUE, log = FALSE,
                         bound = NULL, na = "-", big.mark = "",
                         decimal.mark = getOption("OutDec"),
                         bound_provenance = NULL) {
  if (!is.numeric(values)) .bridge_error("Supply numeric Bayes factor values.")
  adaptive <- is.null(digits)
  if (!adaptive) {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits != floor(digits) || digits < 0 || digits > 50) {
      .bridge_error("Supply NULL or an integer digits count between 0 and 50.")
    }
    digits <- as.integer(digits)
  }
  if (!(isTRUE(scientific) || isFALSE(scientific))) .bridge_error("Supply TRUE or FALSE for scientific.")
  if (!(isTRUE(log) || isFALSE(log))) .bridge_error("Supply TRUE or FALSE for log.")
  if (!is.character(na) || length(na) != 1L || is.na(na)) .bridge_error("Supply one character string for na.")
  if (!is.character(big.mark) || length(big.mark) != 1L || is.na(big.mark)) {
    .bridge_error("Supply one character string for big.mark.")
  }
  if (!is.character(decimal.mark) || length(decimal.mark) != 1L || is.na(decimal.mark) || !nzchar(decimal.mark)) {
    .bridge_error("Supply one nonempty character string for decimal.mark.")
  }
  if (!is.null(bound)) {
    if (!is.character(bound) || length(bound) != length(values)) {
      .bridge_error("Supply one bound operator per value.")
    }
    bad_op <- !is.na(bound) & !bound %in% c("", "<", ">")
    if (any(bad_op)) .bridge_error("Bound operators must be NA, '', '<', or '>'.")
  }
  if (!is.null(bound_provenance)) {
    if (!is.data.frame(bound_provenance) || !all(c("num", "den") %in% names(bound_provenance)) ||
        nrow(bound_provenance) != length(values)) {
      .bridge_error("Supply a data frame with numeric 'num' and 'den' columns aligned to 'values'.")
    }
  }
  if (!length(values)) return(character())
  if (!log && any(is.finite(values) & values < 0)) {
    .bridge_error("Linear Bayes factors must be nonnegative.")
  }

  fmt_fixed <- function(x, d) {
    if (x == 0) x <- 0
    formatC(x, format = "f", digits = d, big.mark = big.mark, decimal.mark = decimal.mark)
  }

  vapply(seq_along(values), function(i) {
    v <- values[[i]]
    if (is.na(v)) return(na)
    op <- if (!is.null(bound) && !is.na(bound[[i]])) unname(bound[[i]]) else ""
    if (!is.finite(v)) return(paste0(op, as.character(v)))

    # Optional exact rational provenance (v = num / den) overrides double jitter
    has_prov <- !is.null(bound_provenance) &&
      is.finite(bound_provenance$num[[i]]) && is.finite(bound_provenance$den[[i]]) &&
      bound_provenance$num[[i]] > 0 && bound_provenance$den[[i]] > 0
    p_num <- if (has_prov) as.numeric(bound_provenance$num[[i]]) else NA_real_
    p_den <- if (has_prov) as.numeric(bound_provenance$den[[i]]) else NA_real_

    # Log scale: always signed fixed-decimal (default 3 decimals), no reciprocal/scientific, outward bounds
    if (log) {
      d_log <- if (adaptive) 3L else digits
      dir_log <- if (op == ">") "floor" else if (op == "<") "ceil" else "round"
      vr <- .bt_bf_round_dir(v, d_log, dir_log)
      return(paste0(op, fmt_fixed(vr, d_log)))
    }

    # Exact zero on linear scale
    if (v == 0) {
      return(paste0(op, if (adaptive) "0" else fmt_fixed(0, digits)))
    }

    # Linear scale: values in (0, 1) print as reciprocal 1/<denom> using the same magnitude tiers
    use_recip <- if (has_prov) (p_num < p_den) else (v < 1)

    # Magnitude m >= 1 (direct BF >= 1, or reciprocal denominator 1/BF > 1)
    dir_m <- if (!use_recip) {
      if (op == ">") "floor" else if (op == "<") "ceil" else "round"
    } else {
      if (op == ">") "ceil" else if (op == "<") "floor" else "round"
    }
    log10_m <- if (has_prov) {
      if (use_recip) log10(p_den) - log10(p_num) else log10(p_num) - log10(p_den)
    } else {
      if (use_recip) -log10(v) else log10(v)
    }
    m <- if (log10_m > 307) Inf else if (has_prov) {
      if (use_recip) p_den / p_num else p_num / p_den
    } else {
      if (use_recip) 1 / v else v
    }

    # Overflowing reciprocal (subnormal positive input) -> scientific directly via log10_m
    if (!is.finite(m)) {
      d_sci <- if (adaptive) 3L else digits
      s_sci <- .bt_bf_format_sci(log10_m, d_sci, dir_m, decimal.mark)
      return(if (use_recip) paste0(op, "1/(", s_sci, ")") else paste0(op, s_sci))
    }

    if (!adaptive) {
      # Explicit fixed precision override
      mr_check <- .bt_bf_round_dir(m, digits, dir_m)
      if (scientific && (m >= 1e5 || mr_check >= 1e5)) {
        s_sci <- .bt_bf_format_sci(log10_m, digits, dir_m, decimal.mark)
        return(if (use_recip) paste0(op, "1/(", s_sci, ")") else paste0(op, s_sci))
      }
      mr <- mr_check
      if (has_prov && op != "") {
        step <- 10^(-digits)
        r_num <- if (use_recip) p_den else p_num
        r_den <- if (use_recip) p_num else p_den
        if (dir_m == "floor" && mr * r_den > r_num) mr <- mr - step
        if (dir_m == "ceil"  && mr * r_den < r_num) mr <- mr + step
      }
      s <- fmt_fixed(mr, digits)
      return(if (use_recip && mr > 1) paste0(op, "1/", s) else paste0(op, s))
    }

    # Adaptive magnitude tiers with promotion across tier edges
    m_tier <- m
    for (iter in seq_len(6L)) {
      tier <- .bt_bf_tier(m_tier, scientific = scientific)
      if (identical(tier, "sci")) {
        s_sci <- .bt_bf_format_sci(log10_m, 3L, dir_m, decimal.mark)
        return(if (use_recip) paste0(op, "1/(", s_sci, ")") else paste0(op, s_sci))
      }
      mr <- .bt_bf_round_dir(m, tier, dir_m)
      if (has_prov && op != "") {
        step <- 10^(-tier)
        r_num <- if (use_recip) p_den else p_num
        r_den <- if (use_recip) p_num else p_den
        if (dir_m == "floor" && mr * r_den > r_num) mr <- mr - step
        if (dir_m == "ceil"  && mr * r_den < r_num) mr <- mr + step
      }
      next_tier <- .bt_bf_tier(mr, scientific = scientific)
      if (identical(next_tier, tier)) {
        s <- fmt_fixed(mr, tier)
        return(if (use_recip && mr > 1) paste0(op, "1/", s) else paste0(op, s))
      }
      m_tier <- mr
    }
    s_sci <- .bt_bf_format_sci(log10_m, 3L, dir_m, decimal.mark)
    if (use_recip) paste0(op, "1/(", s_sci, ")") else paste0(op, s_sci)
  }, "")
}

#' @rdname evidence
#' @order 10
print.bt_bf <- function(x, digits = NULL, scientific = TRUE, ...) {
  dots <- .bt_bf_print_dots(list(...))
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  big_mark <- if (is.null(dots$big.mark)) "" else dots$big.mark
  dec_mark <- if (is.null(dots$decimal.mark)) getOption("OutDec") else dots$decimal.mark
  lbl <- if (isTRUE(x$log)) "log(BF10)" else "BF10"
  models <- attr(x, "model_names", exact = TRUE)
  ctx <- if (is.character(models) && length(models) == 2L && !anyNA(models)) {
    paste0(" (", models[1L], " vs ", models[2L], ")")
  } else ""
  val <- bt_format_bf(x$bf, digits = digits, scientific = scientific,
                      log = isTRUE(x$log), na = na_str,
                      big.mark = big_mark, decimal.mark = dec_mark)
  cat(lbl, ctx, " = ", val, "\n", sep = "")
  invisible(x)
}
#' @rdname evidence
#' @order 11
print.bt_bf_repetitions <- function(x, digits = NULL, scientific = TRUE, ...) {
  dots <- .bt_bf_print_dots(list(...))
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  big_mark <- if (is.null(dots$big.mark)) "" else dots$big.mark
  dec_mark <- if (is.null(dots$decimal.mark)) getOption("OutDec") else dots$decimal.mark
  dots$big.mark <- NULL
  dots$decimal.mark <- NULL
  if (is.null(dots$quote)) dots$quote <- FALSE
  lbl <- if (isTRUE(x$log)) "log(BF10)" else "BF10"
  models <- attr(x, "model_names", exact = TRUE)
  ctx <- if (is.character(models) && length(models) == 2L && !anyNA(models)) {
    paste0(" (", models[1L], " vs ", models[2L], ")")
  } else ""
  cat(lbl, ctx, " (", length(x$bf), " repetitions)\n", sep = "")
  formatted <- bt_format_bf(x$bf, digits = digits, scientific = scientific,
                            log = isTRUE(x$log), na = na_str,
                            big.mark = big_mark, decimal.mark = dec_mark)
  do.call(print, c(list(formatted), dots))
  cat("Median-based ", lbl, " = ",
      bt_format_bf(x$bf_median_based, digits = digits, scientific = scientific,
                   log = isTRUE(x$log), na = na_str,
                   big.mark = big_mark, decimal.mark = dec_mark),
      "\n", sep = "")
  invisible(x)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Posterior model probabilities by repetition
#'
#' Normalizes comparable evidence records for `post_prob()`.
#'
#' @section Model and estimand of model probabilities across repetitions:
#' Let \eqn{a_j} be prior weights and \eqn{Z_j} marginal likelihoods for
#' the same data. The target for each proposal repetition is
#' \deqn{P(M_j\mid y)=a_j Z_j/\sum_k a_k Z_k.}
#'
#' @section Derivation:
#' 1. Each numeric entry denotes a model. Each bridge record denotes one
#'    model across repetitions. `.evidence_rows()` aligns their log estimates.
#' 2. For each row of `ll` subtract the largest active log evidence, then
#'    add log prior weights. Subtract the largest resulting `z` before
#'    exponentiating into `mass`. Both common factors cancel on division
#'    by the row sum.
#'
#' @section What must not change:
#' Keep zero prior probabilities zero. Average neither the evidence nor
#' the probabilities across proposal sets.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-evidence-api.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x,... Records or numeric log evidences.
#' @param prior_prob Prior weights, equal by default.
#' @param model_names Optional labels in model order.
#' @return A probability vector or a matrix with a row per repetition.
#' @name post_prob.bt_bridge_result
#' @noRd
NULL

#' @rdname evidence
#' @order 21
post_prob.bt_bridge_result <- function(x, ..., prior_prob = NULL, model_names = NULL) {
  inputs <- list(x,...)
  # An unclassed vector is a collection of distinct model evidences.
  # A bridge record alone owns repeated estimates of the same model.
  sizes <- vapply(inputs,function(z) if (inherits(z,"bt_bridge_result")) 1L else length(.log_values(z)),integer(1))
  n <- sum(sizes)
  if (n<2L) .bridge_error("Supply at least two models.")
  if (is.null(model_names)) {
    labels <- vapply(as.list(substitute(list(x,...)))[-1L],deparse1,"",USE.NAMES=FALSE)
    model_names <- rep(labels,sizes)
  }
  inputs <- do.call(c,unname(lapply(inputs,function(z) {
    if (inherits(z,"bt_bridge_result")) list(z) else as.list(unname(z))
  })))
  if (!is.character(model_names) || !is.null(dim(model_names)) || length(model_names)!=n || anyNA(model_names) ||
      any(!nzchar(model_names))) .bridge_error("Supply one name per model.")
  if (is.null(prior_prob)) prior_prob <- rep(1,n)
  if (!is.numeric(prior_prob) || length(prior_prob)!=n || !is.null(dim(prior_prob)) ||
      any(!is.finite(prior_prob) | prior_prob<0) || !any(prior_prob>0)) {
    .bridge_error("Use nonnegative model probabilities with positive total mass.")
  }
  ll <- .evidence_rows(inputs)
  active <- prior_prob>0
  z <- ll[,active,drop=FALSE]
  z <- sweep(z-apply(z,1L,max),2L,log(prior_prob[active]),"+")
  mass <- exp(z-apply(z,1L,max))
  ll[,] <- 0
  ll[,active] <- mass/rowSums(mass)
  colnames(ll) <- make.unique(model_names)
  if (nrow(ll)==1L) ll[1L,] else ll
}
#' @rdname evidence
#' @order 22
post_prob.numeric <- post_prob.bt_bridge_result

#' @rdname evidence
#' @order 23
as.data.frame.bt_bf <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  if (...length()) .bridge_error("Unexpected Bayes factor conversion arguments.")
  data.frame(component="summary",parameter=if (x$log) "log_BF" else "BF",value=x$bf,
             row.names=row.names,stringsAsFactors=stringsAsFactors)
}
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Spread of repeated Bayes factors
#'
#' Adds descriptive statistics when converting `bf.bt_bridge_result()` to a table.
#'
#' @section Model and estimand of the range and interquartile range:
#' For paired estimates \eqn{v_r} on the requested scale, report the minimum,
#' maximum and \eqn{Q(0.75)-Q(0.25)} across repetitions. A population
#' uncertainty interpretation of this spread is Not stated.
#'
#' @section Derivation:
#' 1. Apply `range` and `IQR` directly to `x$bf` using the default type 7
#'    quartiles described in `bt_quantiles()`. Copy the median-based ratio separately.
#'
#' @section What must not change:
#' The interquartile range is on the reported scale. It does not estimate
#' the Monte Carlo error from the shared posterior draws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-evidence-api.R`
#' * `tests/testthat/test-maths-t7.R`
#'
#' @param x Repeated comparison.
#' @param row.names,optional,stringsAsFactors Data frame conversion options.
#' @param ... No extra arguments.
#' @return Rows for individual estimates, median-based result, endpoints and spread.
#' @name as.data.frame.bt_bf_repetitions
#' @noRd
NULL

#' @rdname evidence
#' @order 24
as.data.frame.bt_bf_repetitions <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  if (...length()) .bridge_error("Unexpected Bayes factor conversion arguments.")
  n <- length(x$bf)
  key <- if (x$log) "log_BF" else "BF"
  data.frame(component=rep(c("repetitions","summary"),c(n,4L)),
    parameter=c(sprintf("%s[%d]",key,seq_len(n)),
                paste0(key,c("_median_based","_minimum","_maximum","_IQR"))),
    value=c(x$bf,x$bf_median_based,range(x$bf),stats::IQR(x$bf)),
    row.names=row.names, stringsAsFactors=stringsAsFactors)
}
