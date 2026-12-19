# Sleepstudy regressions on their fitted predictor units. Scaling changes
# the meaning of a diagonal covariance and of a slope without an intercept.
# Keep the raw and standardized fits separate.
library(BayesTools)
data <- lme4::sleepstudy
data$y <- as.numeric(scale(data$Reaction))
data$Late <- pmax(data$Days - 4.5, 0)
data$Phase <- factor(ifelse(data$Days < 5, "early", "late"))
contrasts(data$Phase) <- contr.treatment(levels(data$Phase))
forms <- list(slope_only = y ~ Days + diag(0 + Days | Subject),
              intercept_slope = y ~ Days + (1 + Days | Subject),
              diagonal = y ~ Days + diag(1 + Days | Subject),
              two_slopes = y ~ Days + Late + (1 + Days + Late | Subject),
              factor_slope = y ~ Days + Phase + diag(1 + Days + Phase | Subject))
forms$allocation <- forms$diagonal

# The same design columns drive the fixed part and the subject-specific
# deviations. Keep a map into original units for each fitted basis.
prepare <- function(case, scaling) {
  slopes <- c("Days", switch(case, two_slopes = "Late", factor_slope = "Phase"))
  scaled <- switch(scaling, raw = character(), partial = "Days", scaled = setdiff(slopes, "Phase"))
  df <- data
  for (name in scaled) df[[name]] <- as.numeric(scale(df[[name]]))
  formula <- reformulate(slopes)
  design <- bt_design(formula, df, scale = FALSE, contrast = "treatment")
  raw <- bt_design(formula, data, scale = FALSE, contrast = "treatment")
  transform <- bt_basis(raw)
  if (length(scaled)) {
    standardized <- bt_basis(bt_design(formula, data, contrast = "treatment"))
    take <- design$terms %in% scaled
    transform[, take] <- standardized[, take, drop = FALSE]
  }
  stopifnot(max(abs(raw$matrix %*% transform - design$matrix)) < 1e-8)
  widths <- vapply(design$terms, function(term) {
    if (term %in% c("intercept", "Phase", scaled)) 2 else 2 / sd(data[[term]])
  }, numeric(1))
  list(data = df, design = design, transform = transform, widths = widths,
       labels = sub("^Phase$", "Phase[late]", design$terms),
       correlated = case %in% c("intercept_slope", "two_slopes"))
}

# LKJ(1) by independent partial correlations. With three columns the two
# correlations with the first column are transformed Beta(3/2,3/2).
# The residual correlation of columns two and three is uniform.
fit_slope <- function(case, setup) {
  width <- setup$widths
  p <- length(width)
  coefficients <- paste0("b", seq_len(p))
  normal <- function(sd) prior("normal", list(0, sd))
  half <- function(sd) prior("normal", list(0, sd), list(0, Inf))
  laws <- c(setNames(lapply(width, normal), coefficients), list(sigma = half(1)))
  random <- if (case == "slope_only") 2L else seq_len(p)
  sd_ids <- paste0("s", random)
  side <- character()
  monitor <- "subject"
  if (case == "allocation") {
    laws$total <- half(1)
    laws$share <- prior("beta", list(1,1))
    side <- c("s1 <- total*sqrt(share)", "s2 <- total*sqrt(1-share)")
    monitor <- c(monitor, sd_ids)
  } else laws[sd_ids] <- lapply(width[random], half)
  if (setup$correlated) {
    shape <- p / 2
    laws$p12 <- prior("beta", list(shape, shape))
    side <- c(side, "r12 <- 2*p12 - 1", "d12 <- sqrt(1 - pow(r12, 2))")
    monitor <- c(monitor, "r12")
    if (p == 3L) {
      laws$p13 <- laws$p12
      laws$p23 <- prior("beta", list(1,1))
      side <- c(side, "r13 <- 2*p13 - 1", "partial <- 2*p23 - 1", "d13 <- sqrt(1 - pow(r13,2))",
                "r23 <- r12*r13 + d12*d13*partial")
      monitor <- c(monitor, "r13", "r23")
    }
  }
  if (case == "allocation") {
    # Mean-centered random coefficients are the fitted subject means.
    block <- sprintf("beta[j,%d] ~ dnorm(b%d, pow(s%d,-2))", random, random, random)
  } else {
    innovation <- paste0("z[j,", random, "]")
    block <- paste(innovation, "~ dnorm(0,1)")
    if (setup$correlated) {
      innovation[2L] <- "r12*z[j,1] + d12*z[j,2]"
      if (p == 3L) {
        innovation[3L] <- "r13*z[j,1] + d13*(partial*z[j,2] + sqrt(1-pow(partial,2))*z[j,3])"
      }
    }
    block <- c(block, sprintf("beta[j,%d] <- b%d + s%d*(%s)", random, random, random, innovation))
    if (case == "slope_only") block <- c(block, "beta[j,1] <- b1")
  }
  group <- factor(data$Subject)
  code <- c("model {", side, "for(j in 1:J){", block, "}",
            "subject <- beta[target,2] - b2",
            "for(i in 1:N){ y[i] ~ dnorm(inprod(beta[group[i],], X[i,]), pow(sigma,-2)) }", "}")
  inputs <- list(y = data$y, X = unname(setup$design$matrix), N = nrow(data),
                 group = as.integer(group), J = nlevels(group), target = match("308", levels(group)))
  model <- bt_model(paste(code, collapse = "\n"), inputs, laws, derived = setNames(monitor, monitor))
  fit <- bt_fit(model, chains = 4L, adapt = 1000L, burnin = 2000L,
                sample = if (case == "allocation") 8000L else 4000L, seed = 219L)
  if (case == "two_slopes") {
    ordinate <- exp(bt_log_density(laws$p12, .5)) / 2
    print(c(BayesTools = ordinate, LKJ = 2 / pi))
    stopifnot(abs(ordinate - 2 / pi) < 1e-8)
  }
  as.matrix(fit$population)
}

# Restore coefficient units on each draw. A change of basis A acts on a
# full covariance by A V A', including all intercept-slope cross terms.
posterior <- function(x, setup, original = FALSE) {
  labels <- setup$labels
  p <- length(labels)
  coefficients <- x[, paste0("b", seq_len(p)), drop = FALSE]
  random <- which(paste0("s", seq_len(p)) %in% colnames(x))
  deviations <- x[, paste0("s", random), drop = FALSE]
  if (setup$correlated) {
    pairs <- which(lower.tri(diag(p)), arr.ind = TRUE)
    rho <- x[, paste0("r", pairs[,2L], pairs[,1L]), drop = FALSE]
    colnames(rho) <- paste0("cor(", labels[pairs[,2L]], ",", labels[pairs[,1L]], ")")
  }
  if (original) {
    stopifnot(setup$correlated)
    A <- setup$transform
    coefficients <- coefficients %*% t(A)
    for (i in seq_len(nrow(x))) {
      correlation <- diag(p)
      correlation[pairs] <- rho[i, ]
      correlation <- correlation + t(correlation) - diag(p)
      D <- diag(deviations[i, ])
      transformed <- A %*% D %*% correlation %*% D %*% t(A)
      deviations[i, ] <- sqrt(diag(transformed))
      rho[i, ] <- cov2cor(transformed)[pairs]
    }
  }
  colnames(coefficients) <- labels
  colnames(deviations) <- paste0("sd(", labels[random], ")")
  out <- cbind(coefficients, sigma = x[, "sigma"], deviations)
  if (setup$correlated) out <- cbind(out, rho)
  if (!original) out <- cbind(out, "Subject 308 slope" = x[, "subject"])
  out
}

# The locked lme4 intervals are from the original parametric bootstrap
# (499 simulations, seed 319). Refit the matched ML model to verify labels
# and estimates and use the retained intervals for those exact references.
reference <- function(case, setup, scaling) {
  fit <- lme4::lmer(forms[[case]], data = setup$data, REML = FALSE)
  fixed <- lme4::fixef(fit)
  V <- lme4::VarCorr(fit)$Subject
  labels <- function(x) sub("^Phaselate$", "Phase[late]", sub("^[(]Intercept[)]$", "intercept", x))
  terms <- labels(colnames(V))
  estimates <- c(setNames(fixed, labels(names(fixed))), sigma = sigma(fit),
                 setNames(sqrt(diag(V)), paste0("sd(", terms, ")")))
  if (setup$correlated) {
    pair <- which(lower.tri(V), arr.ind = TRUE)
    labels <- paste0("cor(", terms[pair[,2L]], ",", terms[pair[,1L]], ")")
    estimates <- c(estimates, setNames(cov2cor(V)[pair], labels))
  }
  estimates <- c(estimates, "Subject 308 slope" = lme4::ranef(fit)$Subject["308", "Days"])
  path <- file.path("tests/scenarios/results/random-slope-scales", paste0(gsub("_", "-", case), ".txt"))
  rows <- grep(paste0(" +lme4 +", scaling, " +"), readLines(path), value = TRUE)
  fields <- strsplit(trimws(rows), " +")
  values <- t(vapply(fields, function(row) {
    values <- tail(row, 5L)
    values[values == "NA"] <- NA_character_
    as.numeric(values)
  }, numeric(5)))
  names <- vapply(fields, function(row) paste(head(row[-(1:3)], -5L), collapse = " "), "")
  stopifnot(identical(names, names(estimates)), max(abs(values[,1L] - estimates)) < .005)
  data.frame(parameter = names, lme4 = as.numeric(estimates),
             lme4_lower = values[,3L], lme4_upper = values[,4L], SE = values[,5L])
}

pair <- function(x, ml, model, basis) {
  stopifnot(identical(colnames(x), ml$parameter), all(is.finite(x)))
  q <- t(apply(x, 2, quantile, probs = c(.025, .975)))
  result <- data.frame(model, basis, ml, BayesTools = colMeans(x), lower = q[,1L], upper = q[,2L],
                       row.names = NULL)
  print(result[, c("parameter", "BayesTools", "lower", "upper", "lme4", "lme4_lower", "lme4_upper")],
        row.names = FALSE, digits = 3)
  result
}

comparisons <- list()
for (case in names(forms)) {
  scales <- if (case == "two_slopes") c("raw", "partial", "scaled") else c("raw", "scaled")
  for (scaling in scales) {
    name <- paste(case, scaling, sep = "_")
    setup <- prepare(case, scaling)
    ml <- reference(case, setup, scaling)
    x <- fit_slope(case, setup)
    cat("\n", case, scaling, "\n")
    fitted <- posterior(x, setup)
    comparisons[[name]] <- pair(fitted, ml, case, scaling)
    if (case == "two_slopes") {
      if (scaling == "raw") original_ml <- ml[ml$parameter != "Subject 308 slope", ]
      original <- posterior(x, setup, original = TRUE)
      cat("\nOriginal units\n")
      comparisons[[paste0(name, "_original")]] <- pair(original, original_ml, "two_slopes_original", scaling)
    }
  }
}
slope_table <- do.call(rbind, comparisons)

plot_slopes <- function(x) {
  old <- par(mar = c(4, 10, 3, 1))
  on.exit(par(old))
  for (model in unique(x$model)) {
    block <- x[x$model == model, ]
    terms <- unique(block$parameter)
    scales <- unique(block$basis)
    palette <- c(raw = "#0072B2", partial = "#D55E00", scaled = "#007D62")
    y <- match(block$parameter, terms) + (match(block$basis, scales) - mean(seq_along(scales))) * .25
    plot(NA, xlim = range(block$lower, block$upper, block$lme4_lower, block$lme4_upper),
         ylim = c(.5, length(terms) + 1), yaxt = "n", xlab = "Estimate", ylab = "",
         main = gsub("_", " ", model))
    axis(2, at = seq_along(terms), labels = terms, las = 1, cex.axis = .85)
    segments(0, .5, 0, length(terms) + .5, lty = 3)
    col <- palette[block$basis]
    segments(block$lower, y + .05, block$upper, y + .05, col = col, lwd = 2)
    points(block$BayesTools, y + .05, col = col, pch = 16)
    segments(block$lme4_lower, y - .05, block$lme4_upper, y - .05, col = col, lty = 2)
    points(block$lme4, y - .05, col = col, pch = 4)
    legend("top", c(scales, "BayesTools", "lme4"), col = c(palette[scales], "black", "black"),
           lty = c(rep(1, length(scales)), 1, 2), pch = c(rep(NA, length(scales)), 16, 4),
           bty = "n", horiz = TRUE, cex = .85)
  }
}
if (interactive()) plot_slopes(slope_table)
