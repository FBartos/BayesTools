# Does phylogenetic relatedness explain extra between-species variation
# beyond study and species intercepts in the Lim offspring-size data?
library(BayesTools)
data <- as.data.frame(metafor::escalc(measure = "ZCOR", ri = ri, ni = ni,
                                     data = metadat::dat.lim2014[["o_o_unadj"]]))
data$article <- factor(data$article)
data$species <- factor(data$species)
data$species_phy <- data$species
tree <- ape::compute.brlen(metadat::dat.lim2014[["o_o_unadj_tree"]])
R <- ape::vcv(tree, corr = TRUE)
article <- as.integer(data$article)
species <- as.integer(data$species)
tip <- match(as.character(data$species), tree$tip.label)
stopifnot(!anyNA(tip), identical(sort(unique(tip)), seq_along(tree$tip.label)))

# Independent Gaussian branch innovations generate the tree covariance.
# Verify the path sums against ape before using them as JAGS predictors.
edge <- tree$edge
root <- setdiff(edge[, 1L], edge[, 2L])
stopifnot(length(root) == 1L, all(tree$edge.length >= 0))
paths <- matrix(0, length(tree$tip.label), nrow(edge))
for (i in seq_len(nrow(paths))) {
  node <- i
  while (node != root) {
    branch <- match(node, edge[, 2L])
    paths[i, branch] <- sqrt(tree$edge.length[branch])
    node <- edge[branch, 1L]
  }
}
height <- sqrt(rowSums(paths^2))
stopifnot(max(abs(tcrossprod(paths / height) - R[tree$tip.label, tree$tip.label])) < 1e-8)

fit_species <- function(phylo) {
  sd_prior <- prior("normal", list(0, .5), list(0, Inf))
  laws <- list(alpha = prior("normal", list(0, 1)), sa = sd_prior, ss = sd_prior)
  inputs <- list(y = data$yi, precision = 1 / data$vi, N = nrow(data), a = article, s = species,
                 A = max(article), S = max(species))
  code <- c("model {", "for(j in 1:A){ u[j] ~ dnorm(0,1) }", "for(j in 1:S){ v[j] ~ dnorm(0,1) }")
  derived <- character()
  predictor <- "alpha + sa*u[a[i]] + ss*v[s[i]]"
  if (phylo) {
    laws$sp <- sd_prior
    inputs <- c(inputs, list(branchSD = sqrt(tree$edge.length), height = height, tip = tip,
                             E = nrow(edge)))
    ids <- paste0("phy", seq_along(tree$tip.label))
    code <- c(code, sprintf("path[%d] <- 0", root), "for(k in 1:E){ z[k] ~ dnorm(0,1) }",
              sprintf("path[%d] <- path[%d] + branchSD[%d]*z[%d]",
                      edge[,2L], edge[,1L], seq_len(nrow(edge)), seq_len(nrow(edge))),
              "for(j in 1:S){ effect[j] <- sp*path[j]/height[j] }",
              sprintf("%s <- effect[%d]", ids, seq_along(ids)))
    derived <- setNames(ids, ids)
    predictor <- paste(predictor, "+ effect[tip[i]]")
  }
  code <- c(code, sprintf("for(i in 1:N){ y[i] ~ dnorm(%s, precision[i]) }", predictor), "}")
  model <- bt_model(paste(code, collapse = "\n"), inputs, laws, derived = derived)
  fit <- bt_fit(model, chains = 4L, adapt = 200L, burnin = 400L, sample = 10000L,
                thin = 5L, seed = 1L)

  # Marginalize all latent intercepts analytically before bridging. The
  # retained four (or three) coordinates have precisely this posterior.
  A <- outer(article, article, "==") * 1
  S <- outer(species, species, "==") * 1
  T <- R[as.character(data$species), as.character(data$species)]
  sampling <- diag(data$vi)
  loglik <- function(theta) {
    covariance <- sampling + theta[["sa"]]^2 * A + theta[["ss"]]^2 * S
    if (phylo) covariance <- covariance + theta[["sp"]]^2 * T
    U <- chol(covariance)
    z <- backsolve(U, data$yi - theta[["alpha"]], transpose = TRUE)
    -.5 * (length(z) * log(2*pi) + sum(z^2)) - sum(log(diag(U)))
  }
  evidence <- bt_bridge(fit, loglik, seed = 1L)
  list(draws = as.matrix(fit$population), logml = evidence$logml)
}

phylogenetic <- fit_species(TRUE)
independent <- fit_species(FALSE)
mean_table <- function(fit, keys) {
  x <- fit$draws[, keys]
  cbind(mean = colMeans(x), t(apply(x, 2, quantile, probs = c(.025, .975))))
}
print(mean_table(independent, c("alpha", "sa", "ss")))

# Compare the main estimates with both independent engines. The brms rows
# were generated with the matched, known group covariance and priors.
full_ml <- metafor::rma.mv(yi, vi, random = list(~1 | article, ~1 | species, ~1 | species_phy),
                           R = list(species_phy = R), data = data, method = "ML")
reduced_ml <- metafor::rma.mv(yi, vi, random = list(~1 | article, ~1 | species), data = data, method = "ML")
print(c(full = as.numeric(logLik(full_ml)), reduced = as.numeric(logLik(reduced_ml))))
results <- "tests/scenarios/results/phylogeny"
other <- read.table(file.path(results, "comparison-phylo.txt"), header = TRUE)
brms <- other[other$source == "brms", ]
estimates <- mean_table(phylogenetic, c("alpha", "sa", "ss", "sp"))
comparison <- data.frame(parameter = brms$parameter, BayesTools = estimates[,1L],
  lower = estimates[,2L], upper = estimates[,3L], brms = brms$estimate,
  brms_lower = brms$lCI, brms_upper = brms$uCI,
  metafor = c(coef(full_ml)[1L], sqrt(full_ml$sigma2)), row.names = NULL)
print(comparison)
stopifnot(max(abs(comparison$BayesTools - comparison$brms)) < .04)

# At each selected nuisance draw integrate out the Gaussian intercepts,
# including the pooled effect. Whitening by V(0) puts the determinant
# and quadratic form for any tree SD into one shared eigensystem.
phylo_ordinate <- function(x) {
  A <- outer(article, article, "==") * 1
  S <- outer(species, species, "==") * 1
  F <- t(chol(R[tree$tip.label, tree$tip.label]))[tip, ]
  V <- diag(data$vi) + 1
  spectral <- function(i) {
    U <- chol(V + A*x[i, "sa"]^2 + S*x[i, "ss"]^2)
    B <- backsolve(U, F, transpose = TRUE)
    z <- backsolve(U, data$yi, transpose = TRUE)
    eig <- eigen(crossprod(B), symmetric = TRUE)
    stopifnot(all(eig$values > 0))
    cbind(eig$values, as.vector(crossprod(eig$vectors, crossprod(B, z)))^2)
  }
  selected <- NULL
  kernel <- function(i, sd) {
    if (is.null(selected)) {
      selected <<- unique(i)
      parts <- lapply(selected, spectral)
      roots <<- t(vapply(parts, function(p) p[, 1L], numeric(ncol(F))))
      squares <<- t(vapply(parts, function(p) p[, 2L], numeric(ncol(F))))
    }
    rows <- match(i, selected)
    v <- sd^2
    shift <- roots[rows, , drop = FALSE] * v
    .5 * rowSums(squares[rows, , drop = FALSE] * v / (1 + shift) - log1p(shift)) - 2*v
  }
  roots <- squares <- NULL
  value <- bt_ordinate(x[, "sp"], at = 0, log_kernel = kernel, lower = 0,
                       chain = rep(1:4, each = 10000L), control = list(normalization_points = 2048L))
  stopifnot(is.finite(value$relative_mcse), value$normalization_relative_error < 1e-4)
  c(Savage_Dickey = log(2 * dnorm(0, 0, .5)) - value$log_values, relative_mcse = value$relative_mcse,
    max_normalization_change = value$normalization_relative_error)
}
references <- readLines(file.path(results, "bayes-factor-phylogeny.txt"))
reference <- function(label) as.numeric(tail(strsplit(trimws(grep(label, references, value = TRUE,
                                                                 fixed = TRUE)), " +")[[1L]], 1L))
logbf <- c(bridge = phylogenetic$logml - independent$logml, phylo_ordinate(phylogenetic$draws),
           retained_integral = reference("exact"), brms = reference("bridge sampling (brms)"))
print(logbf)
stopifnot(abs(logbf["bridge"] - logbf["retained_integral"]) < .1)

# Each phylogenetic posterior effect is the contribution of the tree
# component alone, on the Fisher-z scale.
blup <- metafor::ranef(full_ml)$species_phy
effects <- data.frame(species = tree$tip.label,
  BayesTools = colMeans(phylogenetic$draws[, paste0("phy", seq_along(tree$tip.label))]),
  metafor = blup[tree$tip.label, "intrcpt"], row.names = NULL)
print(c(correlation = cor(effects$BayesTools, effects$metafor)))
stopifnot(cor(effects$BayesTools, effects$metafor) > .9)
densities <- lapply(c("sa", "ss", "sp"), function(key) {
  x <- phylogenetic$draws[, key]
  curve <- density(c(-x, x), from = 0, to = .8)
  data.frame(sd = curve$x, posterior = 2*curve$y, prior = 2*dnorm(curve$x, 0, .5))
})
names(densities) <- c("Article", "Species", "Phylogeny")
plot_phylogeny <- function(summary, effects, densities) {
  old <- par(mfrow = c(1, 2), mar = c(4,5,2,1))
  on.exit(par(old))
  index <- seq_len(nrow(summary))
  plot(range(summary$lower, summary$upper), c(.5, 5), type = "n", xlab = "Estimate",
       yaxt = "n", ylab = "", main = "Fisher-z model")
  axis(2, at = index, labels = c("Mean", "Study", "Species", "Tree"), las = 1)
  segments(summary$lower, index, summary$upper, index, col = "#0072B2", lwd = 2)
  segments(summary$brms_lower, index - .15, summary$brms_upper, index - .15, col = "#D55E00", lwd = 2)
  points(summary$BayesTools, index, col = "#0072B2", pch = 16)
  points(summary$brms, index - .15, col = "#D55E00", pch = 16)
  points(summary$metafor, index + .15, pch = 4)
  legend("top", c("BayesTools", "brms", "metafor"), pch = c(16, 16, 4), bty = "n",
         col = c("#0072B2", "#D55E00", "black"), horiz = TRUE, cex = .8)
  plot(effects$metafor, effects$BayesTools, xlab = "metafor BLUP", ylab = "BayesTools",
       main = "Species effects", pch = 16, col = "#0072B2")
  abline(0, 1, lty = 2)
  par(mfrow = c(1, 3))
  for (name in names(densities)) {
    x <- densities[[name]]
    plot(x$sd, x$posterior, xlab = "Standard deviation", ylab = "Density", type = "l",
         col = "#0072B2", lwd = 2, main = name)
    lines(x$sd, x$prior, col = "grey35", lty = 2)
    legend("topright", c("Posterior", "Prior"), col = c("#0072B2", "grey35"), lty = c(1,2), bty = "n")
  }
}
if (interactive()) plot_phylogeny(comparison, effects, densities)
