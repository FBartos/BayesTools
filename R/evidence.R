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

print.bt_bridge_result <- function(x, ...) {
  print(x$diagnostics, row.names=FALSE, ...)
  invisible(x)
}

.evidence_rows <- function(inputs) {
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

print.bt_bf <- function(x, ...) {
  cat(if (x$log) "Log Bayes factor" else "Bayes factor",format(x$bf,...),"\n")
  invisible(x)
}
print.bt_bf_repetitions <- function(x, ...) {
  cat(if (x$log) "Log Bayes factors" else "Bayes factors","\n")
  print(x$bf,...)
  cat("From median log evidence",format(x$bf_median_based,...),"\n")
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
