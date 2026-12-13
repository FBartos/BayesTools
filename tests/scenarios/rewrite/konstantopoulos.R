# Known sampling variances and school and district heterogeneity.
library(BayesTools)
d <- as.data.frame(metadat::dat.konstantopoulos2011)
d <- d[order(d$district, d$school), ]
d$district <- factor(d$district)
d$school <- factor(d$school)
district <- as.integer(d$district)
school <- paste(d$district, d$school, sep = "/")
stopifnot(!anyDuplicated(school), nrow(d) == 56L)
X <- stats::model.matrix(~0 + district, data = d)
ml <- metafor::rma.mv(yi, vi, random = ~1 | district/school, data = d, method = "ML")

school_model <- function(type) {
  sd_prior <- prior("normal", list(0, .5), list(0, Inf))
  laws <- list(alpha = prior("normal", list(0, 1)))
  nulls <- list()
  data <- list(y = d$yi, v = d$vi, N = nrow(d))
  code <- character()
  if (type == "allocation") {
    laws$total <- sd_prior
    laws$share <- prior("beta", list(1, 1))
    code <- c("districtSD <- total*sqrt(share)", "schoolSD <- total*sqrt(1-share)")
  } else {
    laws$schoolSD <- sd_prior
    laws$districtSD <- if (type == "two") prior("point", list(0)) else sd_prior
  }
  # Every school contributes one estimate, so its independent Gaussian
  # effect integrates exactly into its sampling variance in all four fits.
  if (type != "two") {
    # Integrate the district in every nested model. Direct latent sampling
    # left one centered chain close to the zero-SD funnel. The running
    # information is that of a unit Gaussian district effect, reset at
    # every district boundary. Zero SD is an ordinary point of this law.
    if (type == "spike") nulls$districtSD <- prior("point", list(0))
    data$keep <- c(as.numeric(diff(district) == 0L), 0)
    code <- c(code, "info[1] <- 1", "score[1] <- 0", "for (i in 1:N) {",
      "  noise[i] <- v[i]+pow(schoolSD,2)",
      "  y[i] ~ dnorm(alpha+districtSD*score[i]/info[i], 1/(noise[i]+pow(districtSD,2)/info[i]))",
      "  info[i+1] <- 1 + keep[i]*(info[i]-1+pow(districtSD,2)/noise[i])",
      "  score[i+1] <- keep[i]*(score[i]+districtSD*(y[i]-alpha)/noise[i])", "}")
  } else {
    code <- "for (i in 1:N) { y[i] ~ dnorm(alpha, 1/(v[i]+pow(schoolSD,2))) }"
  }
  bt_model(paste(c("model {", code, "}"), collapse = "\n"), data, laws, nulls = nulls)
}

# Marginalize both random effects independently of the graph above. The
# only non-diagonal term per district is its shared intercept variance.
school_score <- function(theta) {
  weight <- 1 / (d$vi + theta[["schoolSD"]]^2)
  residual <- d$yi - theta[["alpha"]]
  district_var <- theta[["districtSD"]]^2
  info <- 1 + district_var * drop(crossprod(X, weight))
  score <- drop(crossprod(X, weight * residual))
  -.5 * (sum(log(2*pi / weight) + weight * residual^2) +
           sum(log(info) - district_var * score^2 / info))
}
run_school <- function(type) {
  fit <- bt_fit(school_model(type), chains = 4L, adapt = 1000L, burnin = 1000L,
                sample = if (type == "spike") 10000L else 5000L, seed = 1L)
  x <- as.matrix(fit$population)
  if (type == "spike") {
    gate <- fit$events[, "districtSD"]
    stopifnot(all(x[!gate, "districtSD"] == 0))
    return(data.frame(included = sum(gate), excluded = sum(!gate),
                      log_BF = if (all(gate) || !any(gate)) NA_real_ else qlogis(mean(gate))))
  }
  if (type == "allocation") {
    x <- cbind(x, districtSD = x[, "total"] * sqrt(x[, "share"]),
               schoolSD = x[, "total"] * sqrt(1 - x[, "share"]))
  } else {
    for (i in c(1L, 501L, 20000L)) {
      p <- x[i, ]
      V <- diag(d$vi + p[["schoolSD"]]^2) + tcrossprod(X) * p[["districtSD"]]^2
      r <- d$yi - p[["alpha"]]
      direct <- -.5 * (nrow(d)*log(2*pi) + as.numeric(determinant(V)$modulus) + sum(r*solve(V,r)))
      stopifnot(abs(direct - school_score(p)) < 1e-5)
    }
  }
  list(x = x, logml = if (type != "allocation") bt_bridge(fit, school_score, seed = 1L)$logml)
}
three <- run_school("three")
two <- run_school("two")
allocation <- run_school("allocation")
spike <- run_school("spike")
print(spike)

# An independent calculation integrates the pooled effect analytically and
# the half-normal scales by adaptive quadrature. Conditional on the school
# SD, each district contributes a weighted mean and its residual sum of squares.
integrated_school <- function(district, school) {
  precision <- 1/(d$vi + school^2)
  n <- drop(crossprod(X, precision))
  score <- drop(crossprod(X, precision * d$yi))
  info <- 1 + district^2 * n
  pool <- 1 + sum(n/info)
  residual <- sum(precision*d$yi^2) - sum(district^2 * score^2/info) - sum(score/info)^2/pool
  -.5 * (sum(log(2*pi / precision)) + sum(log(info)) + log(pool) + residual)
}
evidence_integral <- function(nested) {
  anchor <- integrated_school(if (nested) .25 else 0, .2)
  half <- function(z) 2*dnorm(z, 0, .5)
  quadrature <- function(fun) integrate(function(x) vapply(x, fun, numeric(1L)), 0, Inf,
                                       rel.tol = 1e-6, abs.tol = 1e-10)$value
  value <- quadrature(function(s) {
    density <- function(t) exp(integrated_school(t, s) - anchor)
    half(s) * if (nested) quadrature(function(t) half(t) * density(t)) else density(0)
  })
  anchor + log(value)
}
integral <- c(three = evidence_integral(TRUE), two = evidence_integral(FALSE))

# Matched-prior brms and low-dimensional importance estimates are the
# saved reference values in tests/scenarios/results/konstantopoulos.
evidence <- c(bridge = three$logml - two$logml, integration = unname(integral[1L] - integral[2L]),
              integration_historical = 7.523, brms_historical = 7.556)
print(evidence)
stopifnot(abs(evidence[["bridge"]] - evidence[["integration_historical"]]) < .1,
          max(abs(c(three$logml, two$logml) - integral)) < .1)
statistics <- function(alpha, district, school) {
  c(intercept = mean(alpha), sd_district = mean(district), sd_school = mean(school),
    district_share = mean(district^2/(district^2 + school^2)))
}
summarize <- function(x) statistics(x[, "alpha"], x[, "districtSD"], x[, "schoolSD"])
comparison <- rbind(metafor = statistics(as.numeric(stats::coef(ml)), sqrt(ml$sigma2[1]), sqrt(ml$sigma2[2])),
  BayesTools = summarize(three$x), brms_historical = c(.182,.284,.187,.669),
  allocation = summarize(allocation$x))
print(comparison)
stopifnot(max(abs(comparison["BayesTools",] - comparison["brms_historical",])) < .02)

# Recover both conditional means on the observed grouping levels.
x <- three$x
error <- sweep(matrix(-x[, "alpha"], nrow(x), nrow(d)), 2L, d$yi, "+")
weight <- 1 / outer(x[, "schoolSD"]^2, d$vi, "+")
district_mean <- ((weight * error) %*% X) / ((weight %*% X) + 1/x[, "districtSD"]^2)
school_mean <- x[, "schoolSD"]^2 * weight * (error - district_mean[, district, drop = FALSE])
blup <- metafor::ranef(ml)
agreement <- c(district = cor(colMeans(district_mean), blup[["district"]][levels(d$district), "intrcpt"]),
               school = cor(colMeans(school_mean), blup[["district/school"]][school, "intrcpt"]))
print(agreement)
stopifnot(all(agreement > .99))

# A new true effect excludes sampling noise and averages over both fresh
# random intercepts. Its predictive moments follow from total variance.
pooled_sd <- stats::sd(x[, "alpha"])
prediction <- data.frame(target = c("pooled", "new school in a new district"),
  mean = mean(x[, "alpha"]), SD = c(pooled_sd, sqrt(pooled_sd^2 + mean(x[, "districtSD"]^2 + x[, "schoolSD"]^2))),
  brms_mean_historical = c(.182,.181), brms_SD_historical = c(.096,.364))
print(prediction)
stopifnot(max(abs(prediction$SD - prediction$brms_SD_historical)) < .02)
