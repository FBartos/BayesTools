# Model probabilities require one explicit status per candidate. Losing a
# positive-weight model during fitting changes every other model's odds.
bt_model_weights <- function(logml, prior_weight, status) {
  n <- length(logml)
  fields <- list(logml, prior_weight, status)
  if (!n || !is.numeric(logml) || !is.numeric(prior_weight) || !is.character(status) ||
      any(lengths(fields) != n) || any(vapply(fields, function(x) !is.null(dim(x)), logical(1))) ||
      any(!is.finite(prior_weight) | prior_weight < 0) || !any(prior_weight > 0) ||
      !all(status %in% c("exact", "sampled", "failed", "excluded"))) {
    .draw_error("Supply one log evidence, nonnegative prior weight and model status per candidate.")
  }
  labels <- Filter(Negate(is.null), lapply(fields, names))
  if (length(labels)) {
    .draw_names(labels[[1L]], n, "Models")
    if (!all(vapply(labels, identical, logical(1), labels[[1L]]))) {
      .draw_error("Named model inputs must have identical model order.")
    }
  }
  active <- prior_weight > 0
  if (any(active & (!status %in% c("exact","sampled") | !is.finite(logml)))) {
    .draw_error("Every positive-weight model needs a successful finite log evidence.", "bt_missing_evidence")
  }
  weight <- numeric(n)
  score <- logml[active]
  weight[active] <- exp(.draw_normalize(score - max(score) + log(prior_weight[active]), sum(active)))
  if (length(labels)) names(weight) <- labels[[1L]]
  weight
}

# Pair adjacent weights at each level, then recover the odd prefixes.
# On systems where long double equals double, a sequential running sum
# can put an exact half of the population on the wrong side of a spike.
.weight_prefix <- function(w) {
  n <- length(w)
  if (n < 2L) return(w)
  even <- seq.int(2L,n,by=2L)
  pairs <- .weight_prefix(w[even-1L]+w[even])
  w[even] <- pairs
  odd <- even[even<n]+1L
  w[odd] <- pairs[seq_along(odd)] + w[odd]
  w
}

# Empirical inverse CDF. Never interpolate between a point and a slab.
bt_summary <- function(draws, probs = c(.025, .5, .975)) {
  if (!inherits(draws, "bt_samples")) draws <- bt_samples(draws)
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      (length(probs) && anyDuplicated(paste0("q", probs)))) {
    .draw_error("Supply distinct probabilities between zero and one.")
  }
  values <- as.matrix(draws)
  if (anyNA(values)) .draw_error("Condition on rows where every requested quantity is defined.")
  w <- exp(bt_sample_info(draws)$log_weight)
  w <- w / .weight_prefix(w)[length(w)]
  fields <- c("mean", "sd", if (length(probs)) paste0("q", probs))
  out <- matrix(0, ncol(values), length(fields), dimnames = list(NULL, fields))
  for (j in seq_len(ncol(values))) {
    x <- values[, j]
    if (all(x==x[1L])) {
      out[j,] <- c(x[1L], if (is.infinite(x[1L])) NA_real_ else 0, rep(x[1L],length(probs)))
      next
    }
    mu <- if (any(is.infinite(x))) Inf else sum(w*x)
    sd <- if (is.infinite(mu)) NA_real_ else sqrt(sum(w*(x-mu)^2))
    index <- order(x)
    cdf <- if (any(probs<=.5)) .weight_prefix(w[index])
    reverse <- if (any(probs>.5 & probs<1)) .weight_prefix(rev(w[index]))
    quantiles <- vapply(probs, function(p) {
      if (p == 1) return(max(x))
      # A normalized mass such as .8 can round just below its own
      # boundary when represented by many identical occurrences.
      if (p<=.5) {
        i <- match(TRUE, cdf >= p*(1-8*.Machine$double.eps), nomatch=length(cdf))
        return(x[index[i]])
      }
      i <- match(TRUE, reverse > (1-p)*(1+8*.Machine$double.eps), nomatch=length(index))
      x[index[length(index)+1L-i]]
    }, numeric(1))
    out[j, ] <- c(mu, sd, quantiles)
  }
  data.frame(parameter = if (ncol(values)) colnames(values) else character(), out, row.names=NULL, check.names=FALSE)
}
