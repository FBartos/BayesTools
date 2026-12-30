# A program collects the prior coordinates, the gates and the derived
# quantities of a model. Derived quantities are scalar expressions in the
# common language of JAGS and R, so that the fitted graph and vectorized
# calculations after the fit use the same formulas. Consumers can keep
# further records in the environment.
#
# primitive() declares a coordinate with its prior. A probability between
# zero and one adds a gate, reported under 'label', that sets it to zero.
# define() names a derived quantity. partition() divides one by a Dirichlet
# distribution, with one Beta ratio fewer than parts, or with one Gamma
# amount per part. Sparse distributions always use amounts. The names of derived
# quantities start with 'prefix'.
bt_program <- function(priors = list(), prefix = "value") {
  p <- new.env(parent = emptyenv())
  p$priors <- priors
  p$nulls <- p$expressions <- list()
  p$events <- character()
  p$primitive <- function(name, law, probability = 1, label = name) {
    if (name %in% names(p$priors)) .program_stop("Duplicate model coordinate ", name, ".")
    if (probability == 0) law <- prior("point", list(0))
    if (probability > 0 && probability < 1) {
      law$weight <- probability
      p$nulls[[name]] <- prior("point", list(0), prior_weights = 1 - probability)
      p$events[[name]] <- label
    }
    p$priors[[name]] <- law
    name
  }
  p$define <- function(expression) {
    name <- paste0(prefix, length(p$expressions) + 1L)
    p$expressions[[name]] <- str2lang(expression)
    name
  }
  p$partition <- function(ids, alpha, stem, amounts = FALSE) {
    k <- length(ids)
    if (!k || length(alpha) != k || !all(is.finite(alpha) & alpha > 0)) {
      .program_stop("Use one positive concentration per variance component.")
    }
    if (k == 1L) return(stats::setNames(p$define("1"), ids))
    # A sparse ratio can round to one, which leaves nothing for the others.
    if (amounts || .sparse_partition(alpha)) {
      parts <- vapply(seq_len(k), function(j) p$primitive(paste0(stem, j), prior("gamma", list(alpha[j], 1))), "")
      total <- p$define(paste(parts, collapse = "+"))
      return(stats::setNames(vapply(parts, function(a) p$define(paste(a, "/", total)), ""), ids))
    }
    remainder <- "1"
    values <- stats::setNames(character(k), ids)
    for (j in seq_len(k - 1L)) {
      ratio <- p$primitive(paste0(stem, j), prior("beta", list(alpha[j], sum(alpha[(j + 1L):k]))))
      values[j] <- p$define(paste(remainder, "*", ratio))
      remainder <- p$define(paste0(remainder, " * (1-", ratio, ")"))
    }
    values[k] <- remainder
    values
  }
  class(p) <- "bt_program"
  p
}

# Whether any of the expressions 'x' may involve the coordinate 'id'. A name
# that is neither in the program nor 'known' can depend on anything.
.program_depends <- function(program, x, id, known = character()) {
  names <- unique(unlist(lapply(x, function(value) all.vars(str2lang(value)))))
  seen <- character()
  while (length(names)) {
    if (id %in% names || !all(names %in% c(names(program$priors), names(program$expressions), known))) return(TRUE)
    seen <- c(seen, names)
    names <- setdiff(unique(unlist(lapply(program$expressions[intersect(names, names(program$expressions))], all.vars))), seen)
  }
  FALSE
}

.sparse_partition <- function(alpha) length(alpha) > 1L && min(alpha) < .5

.program_stop <- function(...) .model_stop(paste0(...), "BayesTools_program_error")

# A number or the name of a node as text for an expression
.program_scalar <- function(x) {
  if (is.character(x)) return(x)
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x)) .program_stop("Invalid numerical scale.")
  sprintf("%.17g", x)
}

bt_program_code <- function(program) {
  vapply(names(program$expressions), function(id) {
    rhs <- paste(deparse(program$expressions[[id]], width.cutoff = 500L, control = "keepNA"), collapse = " ")
    paste(id, "<-", rhs)
  }, "")
}

# The derived quantities in every row of 'draws', as an environment
bt_program_values <- function(program, draws, design = NULL) {
  columns <- lapply(seq_len(ncol(draws)), function(i) draws[, i])
  names(columns) <- colnames(draws)
  for (j in seq_along(design$ids)) columns[[paste0("coefficient", j)]] <- columns[[design$ids[j]]]
  # A parameter may have the name of a function, which stays callable.
  functions <- list2env(list(equals = function(x, y) as.numeric(x == y), logit = stats::qlogis), parent = baseenv())
  env <- list2env(columns, parent = functions)
  for (key in names(program$expressions)) {
    value <- eval(program$expressions[[key]], env)
    if (!is.numeric(value) || any(!is.finite(value))) {
      .program_stop("Nonfinite transform at ", key, ". Check units, supports and scales.")
    }
    env[[key]] <- if (length(value) == 1L) rep(value, nrow(draws)) else value
  }
  env
}
