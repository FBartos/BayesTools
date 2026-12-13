# Gaussian, JZS and joint multinomial comparisons in test-bayesfactor.R.
# Sampling settings and prior scales are shared across the paired analyses.
library(BayesTools)
reference <- function(bf) BayesFactor::extractBF(bf, logbf = TRUE)[["bf"]]
sample_model <- function(model, spike = FALSE) {
  bt_fit(model, chains = 4L, adapt = 1000L, burnin = 1000L,
         sample = if (spike) 20000L else 10000L, seed = 1L)
}
compare <- function(case, package, integral, bridge, other = NA_real_) {
  result <- data.frame(case, BayesFactor = package, reference = integral, bridge)
  result$comparison <- other
  stopifnot(all(is.finite(c(package, integral, bridge))), abs(bridge - integral) < .1)
  result
}

# One standardized coefficient gets a Cauchy law directly. A wider term
# shares one inverse-gamma variance, preserving its joint multivariate law.
gaussian <- function(y, terms = list(), scales = rep(.5, length(terms)),
                     intercept = TRUE, spike = FALSE) {
  stopifnot(length(terms) == length(scales))
  data <- list(y = y, N = length(y))
  laws <- list(sigma = prior("gamma", list(.001, .001), list(.01, 100)),
               alpha = if (intercept) prior("uniform", list(-100, 100)) else prior("point", list(0)))
  groups <- names(laws)
  predictors <- "alpha"
  beta <- variance <- character()
  nulls <- list()
  for (j in seq_along(terms)) {
    X <- terms[[j]]
    p <- ncol(X)
    b <- paste0("b", j, "c", seq_len(p))
    x <- paste0("X", j)
    data[[x]] <- unname(X)
    products <- paste(sprintf("%s * %s[i,%d]", b, x, seq_len(p)), collapse = " + ")
    if (p == 1L) {
      laws[[b]] <- prior("cauchy", list(0, scales[j]))
      g <- ""
      predictors <- c(predictors, paste("sigma *", products))
    } else {
      g <- paste0("variance", j)
      laws[[g]] <- prior("invgamma", list(.5, scales[j]^2 / 2))
      groups <- c(groups, g)
      laws[b] <- rep(list(prior("normal", list(0, 1))), p)
      predictors <- c(predictors, sprintf("sigma * sqrt(%s) * (%s)", g, products))
    }
    groups <- c(groups, rep(names(terms)[j], p))
    if (spike && names(terms)[j] == "interaction") nulls[b] <- rep(list(prior("point", list(0))), p)
    beta <- c(beta, b)
    variance <- c(variance, rep(g, p))
  }
  code <- sprintf("model { for(i in 1:N) { y[i] ~ dnorm(%s, pow(sigma, -2)) } }",
                  paste(predictors, collapse = " + "))
  fit <- sample_model(bt_model(code, data, laws, groups = groups, nulls = nulls), spike)
  if (spike) return(qlogis(mean(fit$events[, "interaction"])))
  X <- do.call(cbind, terms)
  mixed <- which(nzchar(variance))
  score <- function(theta) {
    mu <- theta[["alpha"]]
    sigma <- theta[["sigma"]]
    if (length(beta)) {
      b <- theta[beta]
      if (length(mixed)) b[mixed] <- b[mixed] * sqrt(theta[variance[mixed]])
      mu <- mu + sigma * drop(X %*% b)
    }
    sum(dnorm(y, mu, sigma, log = TRUE))
  }
  estimate <- bt_bridge(fit, score, seed = 1L)
  list(logml = estimate$logml, population = fit$population)
}

# For the orthogonal centered columns in these examples, each term's g
# integral separates given an auxiliary Gamma variable. Integrate in log g
# and log Gamma coordinates with the same mesh width as the reference study.
log_total <- function(x) max(x) + log(sum(exp(x - max(x))))
jzs <- function(y, terms, scales = rep(.5, length(terms))) {
  X <- do.call(cbind, terms)
  p <- vapply(terms, ncol, integer(1))
  block <- rep(seq_along(p), p)
  norm <- as.numeric(tapply(colSums(X^2), block, mean))
  stopifnot(max(abs(colMeans(X))) < 1e-8, max(abs(crossprod(X) - diag(norm[block], ncol(X)))) < 1e-8)
  y <- y - mean(y)
  R2 <- as.numeric(tapply(drop(crossprod(X, y))^2, block, sum)) / norm / sum(y^2)
  k <- (length(y) - 1) / 2
  step <- .01
  log_g <- seq(-30, 40, by = step)
  v <- seq(-10, log(10 * k / (1 - sum(R2))) + 3, by = step)
  integrand <- k * v - exp(v) - lgamma(k)
  for (i in seq_along(terms)) {
    h <- norm[i] * exp(log_g)
    base <- dgamma(exp(-log_g), .5, rate = scales[i]^2 / 2, log = TRUE) - log_g -
      .5 * p[i] * log1p(h)
    share <- R2[i] * h / (1 + h)
    integrand <- integrand + vapply(exp(v), function(z) log_total(base + z * share), 0) + log(step)
  }
  log_total(integrand) + log(step)
}

# Paired differences have no intercept. The proper scale prior differs
# slightly from the limiting Jeffreys prior used by BayesFactor.
paired_reference <- function(d, r) {
  s <- exp(seq(log(.01), log(100), by = .002))
  lp <- dgamma(s, .001, rate = .001, log = TRUE) + log(s) - length(d) * log(s)
  # Constants shared by both likelihoods and the scale prior cancel.
  angle <- seq(-pi/2, pi/2, length.out = 8001L)[2:8000]
  delta <- r * tan(angle)
  ll <- function(sd, b) -.5 * (sum(d^2) / sd^2 - 2 * b * sum(d) / sd + length(d) * b^2)
  integrals <- vapply(s, function(sd) {
    values <- ll(sd, delta)
    c(log_total(values), log_total(values[delta > 0]))
  }, numeric(2))
  apply(integrals, 1L, function(v) log_total(v + lp)) - log(8000) + c(0, log(2)) -
    log_total(lp + ll(s, 0))
}
factor_columns <- function(x) {
  basis <- qr.Q(qr(contr.helmert(nlevels(x))))
  basis[as.integer(x), , drop = FALSE]
}
savage_dickey <- function(x, r) {
  log(dcauchy(0, scale = r)) - log(mean(dnorm(x, sd = bw.nrd0(x))))
}
d <- with(sleep, extra[group == "2"] - extra[group == "1"])
r <- sqrt(2)/2
paired <- gaussian(d, list(delta = matrix(1, length(d), 1)), r, intercept = FALSE)
null <- gaussian(d, intercept = FALSE)
ratio <- paired$logml - null$logml
delta <- as.matrix(paired$population)[, "b1c1"]
sd_bf <- savage_dickey(delta, r)
positive <- log(2 * mean(delta > 0))
exact <- paired_reference(d, r)
out <- rbind(
  compare("Paired", reference(BayesFactor::ttestBF(d)), exact[1], ratio, sd_bf),
  compare("Paired positive", reference(BayesFactor::ttestBF(d, nullInterval = c(0, Inf))[1]),
          exact[2], ratio + positive, sd_bf + positive)
)
y <- as.numeric(scale(sleep$extra))
group <- list(group = factor_columns(sleep$group))
subjects <- list(ID = factor_columns(sleep$ID))
independent <- gaussian(y, group)
ratio <- independent$logml - gaussian(y)$logml
out <- rbind(out, compare("Independent", reference(BayesFactor::ttestBF(formula = extra ~ group, data = sleep)),
  jzs(y, group), ratio, savage_dickey(as.matrix(independent$population)[, "b1c1"], .5)))
names(out)[5] <- "Savage_Dickey"
print(out, row.names = FALSE)

# Regressions share a common intercept-only comparator. The QR basis of
# the centered predictors induces covariance n g sigma^2 times the projector.
y <- as.numeric(scale(attitude$rating))
x <- attitude$complaints - mean(attitude$complaints)
simple <- list(complaints = cbind(x / sqrt(mean(x^2))))
predictors <- scale(attitude[c("complaints", "learning", "privileges")], scale = FALSE)
multiple <- list(slopes = sqrt(length(y)) * qr.Q(qr(predictors)))
r <- sqrt(2)/4
null <- gaussian(y)$logml
regression <- rbind(
  compare("Simple", reference(BayesFactor::lmBF(rating ~ complaints, data = attitude, progress = FALSE)),
          jzs(y, simple, r), gaussian(y, simple, r)$logml - null),
  compare("Shared g", reference(BayesFactor::lmBF(rating ~ complaints + learning + privileges,
          data = attitude, progress = FALSE)), jzs(y, multiple, r), gaussian(y, multiple, r)$logml - null)
)
print(regression[, -5], row.names = FALSE)

# Repeated measures retain a single orthonormal subject block, with
# half the prior scale on the independent group effect.
y <- as.numeric(scale(sleep$extra))
set.seed(1L)
bf <- BayesFactor::lmBF(extra ~ group + ID, data = sleep, whichRandom = "ID", progress = FALSE) /
  BayesFactor::lmBF(extra ~ ID, data = sleep, whichRandom = "ID", progress = FALSE)
group_and_subjects <- c(group, subjects)
random <- compare("Group given subject", reference(bf),
  jzs(y, group_and_subjects, c(.5, 1)) - jzs(y, subjects, 1),
  gaussian(y, group_and_subjects, c(.5, 1))$logml - gaussian(y, subjects, 1)$logml)
print(random[, -5], row.names = FALSE)

# The interaction is one shared inclusion event across both contrasts.
tg <- ToothGrowth
tg$dose_f <- factor(tg$dose)
y <- as.numeric(scale(tg$len))
supp <- factor_columns(tg$supp)
dose <- factor_columns(tg$dose_f)
basis <- list(supp = supp, dose = dose, interaction = supp[, 1] * dose)
models <- list(null = list(), supp = basis[1], dose = basis[2], additive = basis[1:2], full = basis)
fits <- lapply(models, function(terms) gaussian(y, terms))
logml <- vapply(fits, function(x) x$logml, 0)
exact <- c(null = 0, vapply(models[-1], function(terms) jzs(y, terms), 0))
set.seed(1L)
anova_bf <- BayesFactor::anovaBF(len ~ supp * dose_f, data = tg, progress = FALSE)
labels <- c("supp", "dose_f", "supp + dose_f", "supp + dose_f + supp:dose_f")
mc <- BayesFactor::extractBF(anova_bf, logbf = TRUE)[labels, ]
spike <- gaussian(y, basis, spike = TRUE)
effects <- rbind(
  compare(labels, mc$bf, unname(exact[-1]), unname(logml[-1] - logml[1])),
  compare("Interaction", mc$bf[4] - mc$bf[3], unname(exact[5] - exact[4]), unname(logml[5] - logml[4]), spike)
)
names(effects)[5] <- "inclusion_gate"
print(effects, row.names = FALSE)
ensemble <- bt_ensemble(lapply(fits, function(fit) fit$population), logml)
prob <- function(x) exp(x - log_total(x))
probabilities <- data.frame(model = names(fits), bridge = exp(attr(bt_sample_info(ensemble), "log_model_mass")),
                             reference = prob(exact), BayesFactor = prob(c(0, mc$bf)))
print(probabilities, row.names = FALSE)
stopifnot(abs(spike - effects$reference[5]) < .2, max(abs(probabilities$bridge - probabilities$reference)) < .02)

# Joint multinomial examples. Independent stick fractions Beta(1, k-j)
# induce Dirichlet(1,...,1) on k cells or on each margin under the null.
stick <- function(prefix, k) {
  ids <- paste0(prefix, "stick", seq_len(k - 1L))
  laws <- setNames(lapply(seq_along(ids), function(j) prior("beta", list(1, k - j))), ids)
  remainder <- "1"
  code <- character()
  for (j in seq_along(ids)) {
    code <- c(code, sprintf("%s[%d] <- %s * %s", prefix, j, ids[j], remainder))
    remainder <- paste0(remainder, " * (1 - ", ids[j], ")")
  }
  code <- c(code, sprintf("%s[%d] <- %s", prefix, k, remainder))
  map <- function(theta) {
    fractions <- theta[ids]
    c(fractions, 1) * cumprod(c(1, 1 - fractions))
  }
  list(laws = laws, code = code, probabilities = map)
}
joint_multinomial <- function(tab, independent) {
  k <- length(tab)
  y <- c(tab)
  if (independent) {
    row_stick <- stick("rowp", nrow(tab))
    column <- stick("colp", ncol(tab))
    laws <- c(row_stick$laws, column$laws)
    code <- c(row_stick$code, column$code, sprintf("p[%d] <- rowp[%d] * colp[%d]",
              seq_len(k), c(row(tab)), c(col(tab))))
    probabilities <- function(theta) c(outer(row_stick$probabilities(theta), column$probabilities(theta)))
    partitions <- list(rowSums(tab), colSums(tab))
  } else {
    full <- stick("p", k)
    laws <- full$laws
    code <- full$code
    probabilities <- full$probabilities
    partitions <- list(y)
  }
  syntax <- paste(c("model {", code, "y[1:K] ~ dmulti(p[1:K], N)", "}"), collapse = "\n")
  model <- bt_model(syntax, list(y = y, K = k, N = sum(y)), laws)
  ll <- function(theta) dmultinom(y, prob = probabilities(theta), log = TRUE)
  estimate <- bt_bridge(sample_model(model), ll, seed = 1L)$logml
  log_mass <- function(counts) {
    lgamma(length(counts)) + sum(lgamma(1 + counts)) - lgamma(sum(counts) + length(counts))
  }
  integral <- lgamma(sum(y) + 1) - sum(lgamma(y + 1)) + sum(vapply(partitions, log_mass, 0))
  stopifnot(abs(estimate - integral) < .05)
  c(bridge = estimate, integral = integral)
}
data("raceDolls", package = "BayesFactor")
tables <- list(raceDolls = as.matrix(raceDolls), mtcars = unclass(table(mtcars$cyl, mtcars$am)))
contingency <- do.call(rbind, lapply(names(tables), function(name) {
  tab <- tables[[name]]
  difference <- joint_multinomial(tab, FALSE) - joint_multinomial(tab, TRUE)
  compare(name, reference(BayesFactor::contingencyTableBF(tab, sampleType = "jointMulti")),
          difference[["integral"]], difference[["bridge"]])
}))
print(contingency[, -5], row.names = FALSE)

# Plot-ready errors for the scenario comparison, on the log BF scale.
comparisons <- rbind(out[c(1, 3), 1:4], effects[1:4, 1:4], regression[1, 1:4])
differences <- data.frame(model = comparisons$case,
  bridge = comparisons$bridge - comparisons$reference,
  BayesFactor_MC = ifelse(comparisons$case %in% labels, comparisons$BayesFactor - comparisons$reference, NA_real_))
print(differences, row.names = FALSE)
