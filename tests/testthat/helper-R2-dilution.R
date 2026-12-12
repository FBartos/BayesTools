# Independent reference for the diluted configuration law of gated R-squared
# budget terms (research/dilution/proposal.md in BayesToolsVerse, "Automatic
# design-based dilution"), copied from the design study's oracle and extended
# for partly absorbed blocks, always-open blocks and the spike state.
# Deliberately not the package algorithm: D(S) is the ratio of residual Gram
# determinants, det(R_S' R_S) / prod_t det(R_t' R_t), with R the columns
# residualized on the compulsory design by lm.fit() and reduced to linearly
# independent columns by pivoted Householder QR; the package uses orthonormal
# residual bases from singular value decompositions. No package code is
# called.

# X: model matrix; blocks: named list of column indices of the gated terms;
# compulsory: column indices projected out (the constant column included when
# the intercept is free); always: column indices of blocks open in every
# configuration (the ungated terms of a spiked budget under its slab).
R2_oracle_log_D <- function(X, blocks, compulsory = integer(), always = list()){

  residual <- function(columns){
    Y <- X[, columns, drop = FALSE]
    if(length(compulsory) == 0L) return(Y)
    stats::lm.fit(X[, compulsory, drop = FALSE], Y)$residuals
  }
  # the linearly independent residual columns of a block (a partly absorbed
  # block keeps the basis of its reduced residual space)
  independent <- function(columns){
    R <- matrix(residual(columns), nrow = nrow(X))
    decomposition <- qr(R, tol = 1e-9)
    R[, decomposition$pivot[seq_len(decomposition$rank)], drop = FALSE]
  }
  R <- lapply(blocks, independent)
  A <- lapply(always, independent)
  log_det <- function(M) as.numeric(determinant(crossprod(M), logarithm = TRUE)$modulus)
  own <- vapply(R, log_det, numeric(1))
  own_always <- sum(vapply(A, log_det, numeric(1)))
  K <- length(blocks)
  open <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), K)))
  colnames(open) <- names(blocks)
  log_D <- apply(open, 1, function(S){
    selected <- c(R[S], A)
    if(length(selected) == 0L) return(0)
    log_det(do.call(cbind, selected)) - sum(own[S]) - own_always
  })
  list(open = open, log_D = log_D)
}

# Base law of the gates: independent probabilities 'pi' or a shared Beta(a, b)
# rate (the mass of a configuration with k of K gates open is
# B(a + k, b + K - k) / B(a, b)).
R2_oracle_log_base <- function(open, pi = NULL, a = NULL, b = NULL){

  if(!is.null(pi)){
    return(as.vector(open %*% log(pi) + (!open) %*% log1p(-pi)))
  }
  k <- rowSums(open)
  lbeta(a + k, b + ncol(open) - k) - lbeta(a, b)
}

# The joint law of a diluted budget: 'base' the raw-gate law q0 (restricted to
# nonempty configurations with 'nonempty', a spike-and-slab total with every
# term gated), 'slab' the tilted law q0 D^omega / Z, and the joint rows of
# the spike ('off' = (1 - on) q0) and the slab ('on' = on q0 D^omega / Z),
# with on the spike's inclusion probability (1 without a spike). Rows are the
# configurations in code order (gate 1 the lowest bit).
R2_oracle_law <- function(X, blocks, compulsory = integer(), always = list(), omega, pi = NULL, a = NULL,
                          b = NULL, nonempty = FALSE, on = 1){

  geometry <- R2_oracle_log_D(X, blocks, compulsory, always)
  log_base <- R2_oracle_log_base(geometry$open, pi, a, b)
  if(nonempty) log_base[rowSums(geometry$open) == 0] <- -Inf
  base <- exp(log_base - max(log_base))
  base <- base / sum(base)
  weight <- base * exp(omega * geometry$log_D)
  slab <- weight / sum(weight)
  data.frame(geometry$open, D = exp(geometry$log_D), base = base, slab = slab, off = (1 - on) * base,
             on = on * slab, check.names = FALSE)
}

# Two predictors with an exact sample correlation 'rho' (centered, unit
# population variance), shifted by 'means'.
R2_oracle_pair <- function(n, rho, seed, means = c(0, 0)){

  set.seed(seed)
  z <- matrix(stats::rnorm(n * 2), n)
  z <- scale(z, scale = FALSE)
  z <- z %*% solve(chol(crossprod(z) / n))
  data.frame(x1 = means[[1L]] + z[, 1], x2 = means[[2L]] + rho * z[, 1] + sqrt(1 - rho^2) * z[, 2])
}

.large_design <- function(K = 13L){

  set.seed(732)
  x <- matrix(stats::rnorm(90 * K), 90, K, dimnames = list(NULL, paste0("x", seq_len(K))))
  x[, 2] <- x[, 2] * 0.6 + x[, 1]
  as.data.frame(x)
}

.large_priors <- function(omega = 1, shared = TRUE, spike = FALSE, inclusion = NULL, weights = NULL){

  total <- prior("beta", list(1.5, 2))
  if(spike) total <- prior_spike_and_slab(total, prior_inclusion = prior("spike", list(0.4)))
  if(is.null(inclusion)){
    inclusion <- if(shared) prior("beta", list(1.3, 2.4)) else prior("spike", list(0.45))
  }
  list(intercept = prior("normal", list(0, 1)),
       R2 = prior_R2(total = total, inclusion = inclusion, dilution = omega,
                     model = R2_model(sigma = 1, weights = weights)))
}
