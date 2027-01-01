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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior coordinates and Dirichlet shares
#'
#' Builds the gates and partitions used by `bt_variance_allocation()` and `bt_r2_budget()`.
#'
#' @section Model and estimand of a gated coordinate and a partition:
#' A primitive with reference probability \eqn{p} and active law \eqn{F} has
#' independent reference law \eqn{(1-p)\delta_0+pF}. Under `bt_gate_prior()`
#' replace \eqn{p} by the raw gate marginal for the primitive and by the
#' effective marginal for an effect masked by the total.
#' For a split with \eqn{K} children and concentrations
#' \eqn{\alpha_j}, let \eqn{A=\sum_j\alpha_j}. The target on the first \eqn{K-1}
#' fractions, with \eqn{s_K=1-\sum_{j<K}s_j}, is
#' \deqn{f(s)=\frac{\Gamma(A)}{\prod_j\Gamma(\alpha_j)}\prod_j s_j^{\alpha_j-1},\qquad s_j>0.}
#' One child receives one. Derived quantities are deterministic functions
#' of the same draw of all primitives.
#'
#' @section Derivation:
#' 1. `primitive` assigns weights \eqn{p,1-p} to the active and zero laws,
#'    fixing the appropriate branch at either endpoint.
#' 2. `partition` can take independent unit-rate Gamma amounts `parts`
#'    with densities \eqn{x_j^{\alpha_j-1}e^{-x_j}/\Gamma(\alpha_j)}.
#'    Set \eqn{x_j=t s_j}. The Jacobian \eqn{t^{K-1}} gives joint density
#'    \eqn{f(s)t^{A-1}e^{-t}/\Gamma(A)}. Dividing by `total` thus removes
#'    an independent Gamma variable. Sparse partitions use this route.
#' 3. Alternatively write \eqn{s_j=h_j u_j} with `remainder` \eqn{h_1=1},
#'    \eqn{h_{j+1}=h_j(1-u_j)}. The triangular Jacobian is \eqn{\prod_{j<K}h_j}.
#'    Substitution in \eqn{f} gives independent `ratio` densities
#'    \deqn{\prod_{j<K}\frac{u_j^{\alpha_j-1}(1-u_j)^{A_{j+1}-1}}{\mathrm B(\alpha_j,A_{j+1})},\qquad A_j=\sum_{i=j}^K\alpha_i.}
#' 4. `define` records each scalar function. `bt_program_code()` emits the
#'    assignments and `bt_program_values()` evaluates them in that order
#'    on each row, repeating constants. Neither adds a density.
#'
#' @section What must not change:
#' Only the primitive coordinates receive priors. Keep all children of a
#' split on one simplex and all uses of a coordinate on the same draw.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-allocation.R`
#' * `tests/testthat/test-r2-budget.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param priors Named existing laws.
#' @param prefix Start of the names of derived quantities.
#' @return An environment of coordinates, gates, expressions and constructors.
#' @name bt_program
#' @noRd
NULL

#' Collect the coordinates and derived quantities of a model
#'
#' Packages build models from prior coordinates, inclusion gates and scalar
#' expressions of both. A program collects them once, so that the fitted JAGS
#' model and calculations from its draws use the same formulas.
#'
#' @param priors prior laws of coordinates that exist already, named by the
#'   coordinate.
#' @param prefix start of the names of derived quantities.
#' @param program a program, or a list with its `expressions`.
#' @param draws matrix of draws with one column per coordinate.
#' @param design optional [bt_design()] whose coefficients the
#'   expressions call `coefficient1`, `coefficient2` and so on.
#'
#' @details
#' The program is an environment with three functions:
#' \describe{
#' \item{`primitive(name, law, probability = 1, label = name)`}{declares a
#' coordinate. A probability between zero and one adds a gate that sets the
#' coordinate to zero, and a probability of zero fixes it there. `label` is
#' the public name of the gate. Supply probabilities in `[0, 1]`.
#' Values outside this range can leave a coordinate always active.}
#' \item{`define(expression)`}{names a derived quantity. The expression is a
#' string in the common language of JAGS and R, including `equals()` and `logit()`.}
#' \item{`partition(ids, alpha, stem, amounts = FALSE)`}{divides one by a
#' Dirichlet distribution with concentrations `alpha` and returns the names of
#' the parts. The coordinates are Beta ratios, one fewer than parts, or with
#' `amounts = TRUE` one unit-rate Gamma amount per part. A concentration
#' below one half also selects Gamma amounts. A single part is fixed at
#' one without a random coordinate.}
#' }
#' Its elements `priors`, `nulls`, `events` and
#' `expressions` contain the declarations. The first two are the arguments
#' `priors` and `nulls` of [bt_regression()].
#'
#' @returns `bt_program()` returns the environment, `bt_program_code()` one JAGS
#' statement per derived quantity, and `bt_program_values()` an environment
#' with the draws and all derived quantities. Nonfinite values raise a
#' `BayesTools_program_error`.
#'
#' @seealso [bt_r2_budget()], which writes a program.
#'
#' @examples
#' p <- bt_program()
#' p$primitive("tau", prior("normal", list(0, 1), list(0, Inf)))
#' share <- p$partition(c("a", "b"), c(1, 1), "part")
#' variance <- p$define(paste("tau^2 *", share[["a"]]))
#' bt_program_code(p)
#' bt_program_values(p, cbind(tau = 1:2, part1 = .25))[[variance]]
#' @rdname bt_program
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

# See bt_program() for the model and derivation.
#' @rdname bt_program
bt_program_code <- function(program) {
  vapply(names(program$expressions), function(id) {
    rhs <- paste(deparse(program$expressions[[id]], width.cutoff = 500L, control = "keepNA"), collapse = " ")
    paste(id, "<-", rhs)
  }, "")
}

# The derived quantities in every row of 'draws', as an environment
# See bt_program() for the model and derivation.
#' @rdname bt_program
bt_program_values <- function(program, draws, design = NULL) .program_env(program, draws, design)

# Without `check`, a transform can overflow or be undefined.
# See bt_program() for the model and derivation.
.program_env <- function(program, draws, design = NULL, check = TRUE) {
  columns <- lapply(seq_len(ncol(draws)), function(i) draws[, i])
  names(columns) <- colnames(draws)
  for (j in seq_along(design$ids)) columns[[paste0("coefficient", j)]] <- columns[[design$ids[j]]]
  # A parameter may have the name of a function, which stays callable.
  functions <- list2env(list(equals = function(x, y) as.numeric(x == y), logit = stats::qlogis), parent = baseenv())
  env <- list2env(columns, parent = functions)
  for (key in names(program$expressions)) {
    value <- eval(program$expressions[[key]], env)
    if (!is.numeric(value) || check && any(!is.finite(value))) {
      .program_stop("Nonfinite transform at ", key, ". Check units, supports and scales.")
    }
    env[[key]] <- if (length(value) == 1L) rep(value, nrow(draws)) else value
  }
  env
}
