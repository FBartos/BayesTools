# Evaluate with a seed and restore the random numbers of the session. The
# generators are fixed, so that a seed has one meaning in every session. R
# does not expose the second number of a Box-Muller pair, which is lost.
#' Evaluate an expression with a seed
#'
#' Evaluates an expression with a seed and restores the state and the kinds of
#' the random number generators of the session.
#'
#' @param seed one integer, or `NULL` to use and advance the session's stream
#'   without changing the generators or restoring their state.
#' @param expr an expression. With a seed it uses the Mersenne-Twister, inversion and rejection
#'   generators, so that a seed gives the same numbers in every session.
#'
#' @details
#' With the Box-Muller generator, a session that has used one Normal number of a pair
#' continues with a new pair.
#'
#' @returns The value of `expr`.
#'
#' @examples
#' identical(bt_with_seed(1, rnorm(3)), bt_with_seed(1, rnorm(3)))
bt_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (!.draw_integer(seed, -.Machine$integer.max)) .model_stop("Supply one integer seed.")
  kinds <- RNGkind()
  before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(.bridge_restore_rng(before, kinds))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}
