# Evaluate with a seed and restore the random numbers of the session. The
# generators are fixed, so that a seed has one meaning in every session. R
# does not expose the second number of a Box-Muller pair, which is lost.
bt_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (!.draw_integer(seed, -.Machine$integer.max)) .model_stop("Supply one integer seed.")
  kinds <- RNGkind()
  before <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(.bridge_restore_rng(before, kinds))
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}
