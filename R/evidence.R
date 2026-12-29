# Keep domain dispatch in the paired packages. A bridge record contains
# all repetitions, while a scalar log evidence uses their median.
bridge_sampler <- function(samples, ...) UseMethod("bridge_sampler")
logml <- function(x, ...) UseMethod("logml")
bf <- function(x1, x2, log = FALSE, ...) UseMethod("bf")
bayes_factor <- function(x1, x2, log = FALSE, ...) UseMethod("bayes_factor")
post_prob <- function(x, ..., prior_prob = NULL, model_names = NULL) UseMethod("post_prob")
error_measures <- function(bridge_object, ...) UseMethod("error_measures")

bridge_sampler.bt_fit <- function(samples, ...) {
  result <- bt_bridge(samples, ...)
  if (is.null(result$bridge)) .bridge_error("A fixed model has no sampled bridge. Use bt_bridge() for its exact evidence.")
  result$bridge
}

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

logml.bt_bridge_result <- function(x, ...) {
  if (...length()) .bridge_error("Unexpected arguments to logml().")
  stats::median(.log_values(x))
}
logml.numeric <- logml.bt_bridge_result

bt_bridge_error_measures <- function(x) {
  if (!inherits(x,"bt_bridge_result")) .bridge_error("Use a completed bridge record.")
  list(cv=x$cv, re2=x$cv^2, percentage=x$percentage, mcse_logml=x$mcse_logml, overlap=x$overlap)
}

error_measures.bt_bridge_result <- function(bridge_object, ...) {
  if (...length()) .bridge_error("Unexpected arguments to error_measures().")
  bt_bridge_error_measures(bridge_object)
}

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

bf.bt_bridge_result <- function(x1, x2, log = FALSE, ...) {
  if (...length() || (!isTRUE(log) && !isFALSE(log))) .bridge_error("Only log = TRUE or FALSE is supported.")
  rows <- .evidence_rows(list(x1,x2))
  report <- if (log) identity else exp
  value <- report(rows[,1]-rows[,2])
  if (length(value)==1L) return(structure(list(bf=value,log=log),class=c("bt_bf","bf_default")))
  structure(list(bf=value,bf_median_based=report(logml(x1)-logml(x2)),log=log),class=c("bt_bf_repetitions","bf_bridge_list"))
}
bf.numeric <- bf.bt_bridge_result
bayes_factor.bt_bridge_result <- bf.bt_bridge_result
bayes_factor.numeric <- bf.bt_bridge_result

.bt_bf_print_dots <- function(dots) {
  if (!length(dots)) return(list())
  keys <- names(dots)
  if (is.null(keys) || any(!nzchar(keys))) .bridge_error("Supply print options by name.")
  if (anyDuplicated(keys)) .bridge_error("Specify each print option once.")
  allowed <- c("quote", "right", "row.names", "max", "na.print",
               "width", "print.gap", "zero.print", "big.mark", "decimal.mark")
  out <- list()
  for (i in seq_along(keys)) {
    m <- pmatch(keys[i], allowed)
    if (is.na(m)) .bridge_error(paste0("Unsupported print argument '", keys[i], "'."))
    canon <- allowed[m]
    if (canon %in% names(out)) .bridge_error(paste0("Specify '", canon, "' once."))
    out[[canon]] <- dots[[i]]
  }
  out
}

bt_format_bf <- function(values, digits = 3L, scientific = TRUE, log = FALSE,
                         bound = NULL, na = "-", big.mark = "",
                         decimal.mark = getOption("OutDec")) {
  if (!is.numeric(values)) .bridge_error("Supply numeric Bayes factor values.")
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits != floor(digits) || digits < 0 || digits > 50) {
    .bridge_error("Supply an integer digits count between 0 and 50.")
  }
  digits <- as.integer(digits)
  if (!(isTRUE(scientific) || isFALSE(scientific))) .bridge_error("Supply TRUE or FALSE for scientific.")
  if (!(isTRUE(log) || isFALSE(log))) .bridge_error("Supply TRUE or FALSE for log.")
  if (!is.character(na) || length(na) != 1L || is.na(na)) .bridge_error("Supply one character string for na.")
  if (!is.character(big.mark) || length(big.mark) != 1L || is.na(big.mark)) {
    .bridge_error("Supply one character string for big.mark.")
  }
  if (!is.character(decimal.mark) || length(decimal.mark) != 1L || is.na(decimal.mark) || !nzchar(decimal.mark)) {
    .bridge_error("Supply one nonempty character string for decimal.mark.")
  }
  if (!is.null(bound) && (!is.character(bound) || length(bound) != length(values))) {
    .bridge_error("Supply one bound operator per value.")
  }
  if (!length(values)) return(character())
  vapply(seq_along(values), function(i) {
    v <- values[[i]]
    if (is.na(v)) return(na)
    op <- if (!is.null(bound) && !is.na(bound[[i]])) unname(bound[[i]]) else ""
    if (!is.finite(v)) return(paste0(op, as.character(v)))
    av <- abs(v)
    av_r <- if (av < 1e15) round(av, digits) else av
    use_sci <- scientific && ((av >= 1e5 || av_r >= 1e5) || (!log && av > 0 && av < 1e-3))
    if (use_sci) {
      parts <- strsplit(sprintf("%.*e", digits, av), "e", fixed = TRUE)[[1L]]
      mant <- if (!identical(decimal.mark, ".")) sub(".", decimal.mark, parts[1L], fixed = TRUE) else parts[1L]
      sign_str <- if (v < 0) "-" else ""
      return(paste0(op, sign_str, mant, " x 10^", as.integer(parts[2L])))
    }
    vr <- if (av < 1e15) round(v, digits) else v
    if (!log && v > 0 && identical(op, "<") && vr == 0) {
      step <- 10^(-digits)
      vr <- ceiling(v / step) * step
    }
    if (vr == 0) vr <- 0
    paste0(op, formatC(vr, format = "f", digits = digits,
                       big.mark = big.mark, decimal.mark = decimal.mark))
  }, "")
}

print.bt_bf <- function(x, digits = 3L, scientific = TRUE, ...) {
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
print.bt_bf_repetitions <- function(x, digits = 3L, scientific = TRUE, ...) {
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
post_prob.numeric <- post_prob.bt_bridge_result

as.data.frame.bt_bf <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  if (...length()) .bridge_error("Unexpected Bayes factor conversion arguments.")
  data.frame(component="summary",parameter=if (x$log) "log_BF" else "BF",value=x$bf,
             row.names=row.names,stringsAsFactors=stringsAsFactors)
}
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
