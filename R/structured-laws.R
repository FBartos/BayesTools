# Structured priors bind to a fitted design. Every increment or coefficient
# in one unit shares the same total, allocation or local scale.
.structured_stop <- function(message) .model_stop(message, "BayesTools_structured_law_error")

.structured_scalar <- function(x) {
  inherits(x, "bt_law") && !inherits(x, "structured_law") && is.null(x$contrast)
}

.structured_positive <- function(x) .law_scalar(x) && x > 0

.ordered_allocation <- function(allocation) {
  if (inherits(allocation, "bt_dirichlet")) allocation <- allocation$parameters
  if (is.numeric(allocation)) {
    if (!is.null(dim(allocation)) || !length(allocation) || any(!is.finite(allocation) | allocation < 0) ||
        abs(sum(allocation) - 1) > 8 * length(allocation) * .Machine$double.eps) {
      .structured_stop("Fixed allocation shares must be nonnegative and sum to one.")
    }
  } else if (!is.null(allocation)) {
    if (!is.list(allocation) || !identical(names(allocation), "alpha") ||
        !is.numeric(allocation$alpha) || !length(allocation$alpha) ||
        !is.null(dim(allocation$alpha)) || any(!is.finite(allocation$alpha) | allocation$alpha <= 0)) {
      .structured_stop("Use list(alpha = ...) for a Dirichlet allocation.")
    }
  }
  allocation
}

# The allocation of one ordered factor of a term with 'size' increments
.ordered_axis_allocation <- function(law, axis, several, size, key) {
  shares <- law$allocation
  if (is.list(shares) && !identical(names(shares), "alpha")) {
    shares <- shares[[axis]]
  } else if (several && !is.null(shares)) {
    .structured_stop(paste0("Name the allocations of ", key, " by its ordered factors, as in list(", axis, " = ...)."))
  }
  if (is.null(shares)) shares <- list(alpha = rep(1, size))
  if (length(if (is.numeric(shares)) shares else shares$alpha) != size) {
    .structured_stop(paste("Allocation length does not match the ordered increments of", key))
  }
  if (size == 1L) 1 else shares
}

#' Ordered effects and shared shrinkage priors
#'
#' Bind a monotone factor or a group of regularized coefficients to a training
#' design. Prior simulation and JAGS compilation share the fitted contrast
#' groups, allocation owners and coefficient ordering.
#'
#' @param total A proper scalar law, including a point law, for the first-to-last
#'   effect under `"cumulative"` or the last level relative to zero under
#'   `"cumulative_levels"`. Supply a single law without a factor contrast.
#' @param allocation A vector of nonnegative fractions summing to one, or
#'   `list(alpha = ...)` with one positive Dirichlet concentration per
#'   increment. A Dirichlet declaration from [prior()] also works.
#'   The default uses a flat Dirichlet. A single increment takes the
#'   whole total. For several ordered factors supply a list named by
#'   factor. Omitted factors use flat Dirichlet allocations.
#' @param contrast The matching fitted contrast. Ordered effects support
#'   `"cumulative"` and `"cumulative_levels"`. Match all ordered factors in the term.
#' @param id Optional allocation ID for sharing across terms and slices
#'   on the same ordered axis. A character vector named by factor shares the allocations
#'   of these factors only.
#' @param prior_weights Positive model weight for the ordered alternative.
#' @param design A fitted predictor design from \code{\link{bt_design}}.
#' @param priors Named priors per coordinate, term or regularization group.
#' @param n Positive integer number of prior draws.
#' @param nulls Optional named null priors for complete gated terms.
#'   For ordered terms use a point at zero. A regularized alternative and a
#'   regularized null own separate global and local scales even when their
#'   declarations are the same.
#' @param fit A current model fit.
#' @param term A term label in the fitted design. Prefix terms in the log
#'   standard deviation design with `"scale:"`.
#' @param quantity Request fitted coordinates, factor cells, ordered totals,
#'   allocation fractions, or the conditional standard deviations of the active
#'   ridge, lasso or horseshoe units. These SDs are reported as zero while
#'   the gate is closed, even with a regularized null. Totals and fractions require an ordered term.
#' @param conditional Keep draws with the named term's inclusion gate open.
#' @param unit An ordered unit of a model, from `model$structured$units`.
#' @param weights Numeric weights named by coefficients. Missing increments
#'   receive zero weight and names outside the unit are ignored.
#'
#' @details
#' The fitted level order determines the direction of the steps. Without
#' `id` each slice has its own allocation. Matching IDs on the same axis
#' share a single allocation within a predictor and must specify identical
#' shares. With cumulative coding the first level is zero. With cumulative-levels coding
#' each level receives an increment, including the first. Each increment is the
#' product of the signed total and a simplex fraction. In an interaction with a
#' polynomial, each of its columns has its own total. In an interaction of
#' several ordered factors, each of them has its own fractions, and an increment
#' is the total times the product of its fractions, as for `mo(a):mo(b)` in brms. Location and log-scale regressions
#' have separate scale and allocation owners even when their terms have
#' identical names. Allocation draws remain defined when
#' the inclusion gate is closed.
#'
#' In an interaction of factors, the coordinates of a centered factor depend on
#' the order of its levels. Treatment and independent priors of such a term need
#' an untruncated normal law with mean zero or a point at zero. This also
#' applies to a scalar [prior()] assigned to a term with a centered
#' factor of more than two levels. When all centered factors have two
#' levels, any law symmetric about zero is allowed. A single
#' binary factor can have a directional prior on its contrast, including
#' in an interaction with numeric predictors. Each coordinate of a
#' [bt_mixture()] has its own component. For a term with centered factors
#' a mixture therefore requires those factors to be binary. `bt_expand_priors()` refuses
#' other laws and ordered priors with a `BayesTools_basis_dependent_prior`
#' condition. A flat \code{\link{prior_jeffreys}} is the same in every basis and is accepted.
#'
#' Centered factors share a local scale across their exchangeable coordinates.
#' Treatment and independent coding give one unit per coordinate, including
#' separate slices crossed with centered factors. The columns of a polynomial
#' belong to one term and share a unit, within each of these coordinates. A ridge unit has Gaussian
#' coefficients with the global standard deviation. Group lasso multiplies that
#' scale by the square root of a Gamma variable with shape \eqn{(d+1)/2} for
#' unit dimension \eqn{d} and rate one half. A horseshoe uses a half-Cauchy
#' local multiplier. A finite slab combines the product and slab scales by
#' adding their inverse variances.
#'
#' Under [prior_g()] the coefficients \eqn{\beta_S} of the included
#' terms have the joint prior
#' \eqn{\beta_S \sim N(0, g\,(X_S'X_S/n)^{-1})}{beta_S ~ N(0, g (X_S'X_S/n)^-1)}
#' in units of `sigma` with centered columns \eqn{X_S}. The covariance
#' of effects on the linear predictor scale includes a factor `sigma^2`.
#' Each set of included terms has the prior of its own model. A change
#' of origin leaves the centered design unchanged. A change of units
#' rescales the slope inversely, preserving its centered contribution. The default law of \eqn{g} is
#' the Zellner-Siow prior with scale \eqn{\sqrt{2}/4}. Because \eqn{g}
#' multiplies the inverse of \eqn{X_S'X_S/n}, the hyper-g prior with parameter
#' \eqn{a} is `prior("betaprime", list(1, a/2 - 1, 1/n))`, and its
#' hyper-g/n version has the scale 1 instead. The terms need
#' continuous predictors and linearly independent columns. A polynomial
#' `poly(x, k)` contributes `k` columns with one gate. Gated terms
#' need a point null at zero.
#'
#' @returns `prior_ordered()` returns a `structured_law` inheriting from `bt_law`. `bt_expand_priors()`
#' returns a named coordinate list. `bt_structured_rng()` returns a
#' `bt_draws` population of the structured terms and their monitored
#' owners. Supply at least one structured term. Ordinary terms outside
#' these groups are omitted. Each term with a null has its own gate with
#' prior odds given by the alternative weight divided by the null weight.
#' `bt_structured_draws()` returns a matrix in retained row order. The
#' default includes closed gates. Coefficients are in fitted coordinates
#' before applying any `multiply_by` attribute. Level effects use the fitted
#' factor contrasts, separately for each polynomial column, without adding
#' the intercept. With no factors, `"levels"` returns the coefficients.
#' `bt_ordered_contrast()` writes a contrast of the increments of an ordered
#' unit as `weights` of the fractions that it depends on, with these factors
#' in `unit$factors` and their dimensions in `size`. Without any of them, the contrast is that multiple of
#' the total.
#'
#' @seealso [prior_regularized()], [prior_g()], [bt_prior_draws()]
#' @examples
#' d <- bt_design(~g, data.frame(g = ordered(letters[1:3])), contrast = "cumulative")
#' p <- prior_ordered(prior("normal", list(0, .5)))
#' simulated <- bt_structured_rng(d, list(g = p), n = 10L)
#' as.matrix(simulated)
#'
#' # Two ordered factors, one fixed split and one random split
#' grid <- expand.grid(a = factor(1:3), b = factor(1:4))
#' both <- bt_design(~ a:b, grid, contrast = "cumulative")
#' split_prior <- prior_ordered(prior("normal", list(0, .5)),
#'   allocation = list(a = c(.2, .8), b = list(alpha = c(1, 2, 1))))
#' bt_structured_rng(both, list("a:b" = split_prior), n = 5L)
#' @rdname structured-laws
#' @order 1
prior_ordered <- function(total, allocation = NULL, contrast = "cumulative", id = NULL, prior_weights = 1) {
  if (!.structured_scalar(total)) .structured_stop("Supply a scalar ordered total prior.")
  .law_context(total)
  .require_proper(total, "the total of an ordered term")
  if (length(contrast) != 1L || !contrast %in% c("cumulative", "cumulative_levels")) {
    .structured_stop("Use cumulative or cumulative_levels coding for an ordered term.")
  }
  if (!is.null(id) && (!is.character(id) || !length(id) || anyNA(id) || !all(nzchar(id)) ||
      (if (is.null(names(id))) length(id) != 1L else !.valid_ids(names(id))))) {
    .structured_stop("Use one allocation ID, or IDs named by the ordered factors.")
  }
  if (!.structured_positive(prior_weights)) .structured_stop("Ordered model weights must be positive.")
  by_factor <- is.list(allocation) && !inherits(allocation, "bt_dirichlet") && !identical(names(allocation), "alpha")
  if (by_factor) {
    if (!length(allocation) || !.valid_ids(names(allocation))) {
      .structured_stop("Use list(alpha = ...) for a Dirichlet allocation, or a list of allocations named by the ordered factors.")
    }
    allocation <- lapply(allocation, .ordered_allocation)
  } else allocation <- .ordered_allocation(allocation)
  structure(list(distribution = "ordered", total = total, allocation = allocation, contrast = contrast,
                 id = id, weight = prior_weights, lower = min(0, total$lower), upper = max(0, total$upper)),
            class = c("structured_law", "bt_law"))
}

#' Shrink regression coefficients towards zero
#'
#' Shrink continuous slopes and factor effects with ridge, lasso or
#' horseshoe priors. A named group shares a global scale and, if specified,
#' a slab variance.
#'
#' @param family One of `"ridge"`, `"lasso"` and `"horseshoe"`.
#' @param scale A positive number or a proper continuous scalar prior on
#'   positive values. The global scale is in fitted coefficient units.
#' @param terms Distinct non-intercept term labels. Under a separate group
#'   name the default selects slopes without a prior of their own.
#' @param slab_scale Positive Student t slab scale for a regularized
#'   horseshoe. Leave unset for the classical horseshoe.
#' @param slab_df Positive degrees of freedom for the slab.
#' @param contrast Optional `"treatment"` (also `"dummy"`), `"independent"`,
#'   `"meandif"` or `"orthonormal"` coding. By default use the design coding.
#'   For an interaction with mixed contrasts omit this argument.
#'
#' @details
#' A continuous slope forms one unit. Treatment coding gives a unit per
#' difference from the reference level and independent coding one per
#' level. Centered factors share a local scale across their exchangeable
#' coordinates, separately within each combination of treatment and
#' indicator columns of their partners. Polynomial columns stay together.
#' Separate groups draw independent scales even with identical scale priors.
#'
#' Conditional on its scales, a unit has independent zero-mean normal
#' coordinates with a common SD. For ridge this is the global scale
#' \eqn{\tau}. For group lasso multiply it by the square root of one
#' Gamma variable with shape \eqn{(d+1)/2} and rate one half for a unit of
#' dimension `d` \insertCite{casella2010ba_penalized}{BayesTools}. Given the
#' global scale each coordinate has variance \eqn{(d+1)\tau^2}. In one
#' dimension this is the ordinary Laplace law with scale \eqn{\tau}.
#'
#' For the horseshoe the SD `s` is the global scale times a standard
#' half-Cauchy local scale. With a finite slab, the variance becomes
#' \eqn{c^2 s^2/(c^2 + s^2)}. The shared slab variance \eqn{c^2} has an
#' inverse gamma law with shape `slab_df / 2` and scale
#' `slab_df * slab_scale^2 / 2` \insertCite{piironen2017ejs_sparsity}{BayesTools}.
#' Even with a finite slab, the horseshoe density is unbounded at zero.
#' Use an explicit point null for inclusion inference there.
#'
#' @returns A `structured_law` inheriting from `bt_law`. Use a named entry
#' in the prior list of [bt_regression()] or [bt_structured_rng()].
#' @references
#' \insertAllCited{}
#' @seealso [prior_factor()], [bt_structured_draws()]
#' @examples
#' prior_regularized("ridge", scale = 0.5)
#' prior_regularized("lasso", scale = 0.5)
#' global <- prior("cauchy", list(0, 0.2), truncation = list(0, Inf))
#' intercept <- prior("normal", list(0, 2))
#' all_slopes <- list(intercept = intercept, sh = prior_regularized("horseshoe", global))
#' priors <- list(
#'   intercept = intercept, disp = prior("normal", list(0, 0.5)),
#'   shrinkage = prior_regularized("horseshoe", scale = global,
#'                                 terms = c("wt", "hp"), slab_scale = 2)
#' )
#' bt_expand_priors(bt_design(~ wt + hp + disp, mtcars), priors)
#' separate <- list(intercept = intercept,
#'                  sh_wt = prior_regularized("horseshoe", global, terms = "wt"),
#'                  sh_hp = prior_regularized("horseshoe", global, terms = "hp"))
#' weather <- transform(airquality, Month = factor(Month))
#' group <- prior_regularized("horseshoe", global, terms = c("Month", "Wind"),
#'                            contrast = "meandif")
#' centered <- bt_design(~ Month + Wind, weather)
#' bt_structured_rng(centered, list(intercept = intercept, sh = group), 5L)
#' month_lasso <- prior_regularized("lasso", global, terms = "Month",
#'                                  contrast = "orthonormal")
prior_regularized <- function(family, scale, terms = NULL, slab_scale = NULL, slab_df = 4, contrast = NULL) {
  if (!is.character(family) || length(family) != 1L || !family %in% c("ridge", "lasso", "horseshoe")) {
    .structured_stop("Choose ridge, lasso or horseshoe regularization.")
  }
  if (!.structured_positive(scale)) {
    if (!.structured_scalar(scale)) .structured_stop("Use a positive scale or scalar scale law.")
    .law_context(scale)
    .require_proper(scale, "a shrinkage scale")
    if (scale$lower < 0 || scale$distribution == "point") {
      .structured_stop("A learned global scale needs a positive continuous law.")
    }
  }
  if (!is.null(terms) && (!.valid_ids(terms) || !length(terms) || "intercept" %in% terms)) {
    .structured_stop("Supply distinct non-intercept terms in one shrinkage group.")
  }
  if (!is.null(slab_scale) && (family != "horseshoe" || !.structured_positive(slab_scale))) {
    .structured_stop("Only horseshoe shrinkage accepts a positive slab scale.")
  }
  if (!.structured_positive(slab_df)) .structured_stop("Use positive slab degrees of freedom.")
  if (!is.null(contrast)) contrast <- .law_contrast(contrast)
  structure(list(distribution = "regularized", family = family, scale = scale, terms = terms, multiplier = 1,
                 slab_scale = slab_scale, slab_df = slab_df, contrast = contrast,
                 lower = -Inf, upper = Inf, weight = 1), class = c("structured_law", "bt_law"))
}

# Coefficients of centered columns X with the prior covariance
# g (X_S'X_S/n)^-1 of the included columns S, in units of 'sigma'. The default
# g gives them the Zellner-Siow law, a multivariate Cauchy.
#' A shared g prior for continuous regression terms
#'
#' Use one global variance factor and the centered training design to
#' give the included coefficients a joint normal prior.
#'
#' @param g A positive number or a proper continuous scalar prior supported
#'   on nonnegative values. Supply a number for fixed `g`. Mixtures and
#'   moment and inverse moment priors are unavailable.
#' @param terms A character vector of distinct non-intercept location terms.
#'   Under a separate group name, omitting `terms` selects remaining slopes.
#'   Assign separate priors to factors.
#' @param sigma The residual SD parameter name or a positive multiplier.
#'   Use `1` for coefficients in linear predictor units.
#'
#' @details
#' For `n` training rows let \eqn{G = X'X/n} for the group's fitted columns
#' after subtracting their unweighted column means. Given `g` and included
#' columns `S`, the coefficients in units of `sigma` have covariance
#' \eqn{g (G_{SS})^{-1}}. Excluded terms need a zero point null. A polynomial
#' contributes all its columns under one gate. The full centered group must
#' have varying, linearly independent columns. Centering in this calculation
#' does not move the intercept. To put the intercept prior at the predictor
#' means, center the predictors in [bt_design()]. Specify intercept and
#' residual SD priors separately.
#'
#' The default inverse gamma has shape one half and scale one sixteenth.
#' It gives the Zellner-Siow prior with scale \eqn{\sqrt{2}/4}.
#' More generally, inverse gamma shape `a` and scale `b` give an ungated
#' coefficient a Student t law with `2 * a` degrees of freedom and scale
#' \eqn{\sqrt{(b/a)(G^{-1})_{jj}}} in units of `sigma`.
#'
#' The conventional multiplier of the inverse cross-product is `n * g`.
#' For the hyper-g prior of \insertCite{Liang2008;textual}{BayesTools},
#' take `a > 2` and give `n * g / (1 + n * g)` a Beta(1, a/2 - 1) law.
#' For hyper-g/n use scale one in the beta prime law below.
#'
#' @returns A `structured_law` inheriting from `bt_law` with `sigma`
#' stored in the `multiply_by` attribute.
#' @references
#' \insertAllCited{}
#' @seealso [bt_expand_priors()], [bt_structured_rng()], [bt_effect_draws()]
#' @examples
#' priors <- list(intercept = prior("normal", list(0, 5)), JZS = prior_g())
#' d <- bt_design(~ complaints + learning, attitude)
#' bt_structured_rng(d, priors, 5L)
#' prior_g(g = 1)
#' a <- 3
#' n <- nrow(attitude)
#' prior_g(g = prior("betaprime", list(1, a/2 - 1, 1/n)))
prior_g <- function(g = prior("invgamma", list(1/2, 1/16)), terms = NULL, sigma = "sigma") {
  if (!.structured_positive(g)) {
    if (!.structured_scalar(g) || inherits(g, "bt_mixture")) .structured_stop("Use a positive number or a scalar prior for g.")
    .law_context(g)
    .require_proper(g, "the prior of g")
    if (g$lower < 0 || g$distribution == "point" ||
        !(.direct_site(g) || g$distribution %in% c("invgamma", "invchi", "betaprime"))) {
      .structured_stop("The prior of g needs a positive continuous law.")
    }
  }
  if (!is.null(terms) && (!.valid_ids(terms) || !length(terms) || "intercept" %in% terms)) {
    .structured_stop("Supply distinct non-intercept terms that share g.")
  }
  if (!.structured_positive(sigma) && !(is.character(sigma) && length(sigma) == 1L && .valid_ids(sigma))) {
    .structured_stop("Use a positive number or the name of the residual SD for sigma.")
  }
  structure(list(distribution = "regularized", family = "g", g = g, terms = terms, multiplier = 1,
                 lower = -Inf, upper = Inf, weight = 1), class = c("structured_law", "bt_law"), multiply_by = sigma)
}

# The Gram matrix of terms that share g, with divisor n
.shared_gram <- function(design, ids) {
  X <- .design_part(design, ids)$matrix[, ids, drop = FALSE]
  X <- sweep(X, 2L, colMeans(X))
  G <- crossprod(X) / nrow(X)
  size <- sqrt(diag(G))
  if (any(!is.finite(size) | size <= 0) || min(eigen(G / outer(size, size), symmetric = TRUE, only.values = TRUE)$values) < 1e-10) {
    .structured_stop("A shared g prior needs varying and linearly independent predictors.")
  }
  G
}

# Rows of independent coordinates as coefficients with the precision G, and back
.gram_whiten <- function(z, G) t(backsolve(chol(G), t(z)))
.gram_color <- function(x, G) x %*% t(chol(G))

# The coordinates of a centered factor depend on the order of its levels. Only
# a prior that is the same in every basis treats the levels alike. This concerns
# interactions with a factor of other contrasts and scalar priors, which leave
# the contrasts to the formula. Two levels have one coordinate, up to its sign.
# Each coordinate of a mixture has its own component, so that a mixture of
# normal laws depends on the basis.
.basis_invariant <- function(law, two_levels) {
  if (inherits(law, "structured_law")) return(law$distribution != "ordered")
  if (!is.null(law$contrast) && law$contrast %in% c("meandif", "orthonormal")) return(TRUE)
  if (law$distribution == "flat") return(TRUE)
  if (two_levels) return(.symmetric_law(law))
  if (law$distribution == "point") return(law$lower == 0)
  law$distribution == "normal" && law$parameters[[1L]] == 0 && law$lower == -Inf && law$upper == Inf
}

# A mixture is also symmetric when its components are mirror images.
.symmetric_law <- function(law) {
  laws <- if (inherits(law, "bt_mixture")) law$laws else list(law)
  weights <- if (inherits(law, "bt_mixture")) law$probability else 1
  weigh <- function(sign) {
    keys <- vapply(laws, function(x) {
      p <- unlist(x$parameters)
      # The limits of a uniform law are its parameters.
      if (x$distribution == "uniform") p <- numeric() else
        if (x$distribution %in% c("point", "normal", "t", "cauchy", "laplace", "moment", "invmoment")) p[1L] <- sign * p[1L]
      paste(x$distribution, paste(format(c(p, sort(sign * c(x$lower, x$upper))) + 0, digits = 15L, trim = TRUE), collapse = " "))
    }, "")
    tapply(weights, keys, sum)
  }
  isTRUE(all.equal(weigh(1), weigh(-1)))
}

# Scalar laws are checked for the terms in 'assigned' only. In a model they can
# also be the conditional laws of a variance budget, which has its own contrasts.
.check_basis_invariance <- function(design, laws, assigned = character()) {
  laws <- laws[!vapply(laws, function(law) is.null(law$contrast), logical(1)) | names(laws) %in% assigned]
  for (term in unique(design$terms[design$ids %in% names(laws)])) {
    coding <- design$term_contrast[[term]]
    centered <- names(coding)[coding %in% c("meandif", "orthonormal")]
    if (!length(centered)) next
    two_levels <- all(lengths(design$levels[centered]) == 2L)
    # The difference between two levels, in means or in slopes of numeric
    # predictors, has a direction that a prior can state.
    if (length(coding) == 1L && two_levels) next
    for (law in unique(laws[intersect(design$ids[design$terms == term], names(laws))])) {
      if (.basis_invariant(law, two_levels)) next
      .model_stop(paste0("The prior of ", term, " depends on the order of the levels of ",
        paste(centered, collapse = " and "), ". Use ",
        if (two_levels) "a prior that is symmetric about zero" else "a normal prior with mean zero",
        ", or prior_factor() with an \"mnormal\", \"mt\" or \"mcauchy\" distribution and the contrast of ",
        centered[[1L]], "."),
        c("BayesTools_basis_dependent_prior", "BayesTools_structured_law_error"))
    }
  }
}

# Expand explicit term assignments before resolving one optional catch-all
# shrinkage group. Unrelated scalar model parameters retain their own names.
# When expanded = TRUE, keys are already resolved coefficient/parameter IDs.
#' @rdname structured-laws
#' @order 2
bt_expand_priors <- function(design, priors) .expand_priors(design, priors, stated = TRUE)

.expand_priors <- function(design, priors, extra = character(), expanded = FALSE, context_keys = NULL, stated = FALSE) {
  .design_check(design)
  if (!is.list(priors) || !.valid_ids(names(priors))) .structured_stop("Name each prior or group once.")
  if (isTRUE(expanded)) {
    for (key in names(priors)) {
      if (!inherits(priors[[key]], "bt_law")) .structured_stop(paste("Invalid prior for", key))
    }
    .check_basis_invariance(design, priors)
    return(priors)
  }
  wanted <- unique(design$terms)
  keys <- names(priors)
  ref_keys <- if (is.null(context_keys)) keys else union(keys, context_keys)
  out <- list()
  default <- NULL
  assigned <- character()
  for (key in keys) {
    law <- priors[[key]]
    if (!inherits(law, "bt_law")) .structured_stop(paste("Invalid prior for", key))
    ids <- key
    is_term <- key %in% wanted
    # Resolve naming convention jointly across priors, nulls, and extra/scale IDs
    # when a key is both a declared term name (e.g., predictor "mu_x" or "log_tau_x")
    # and an expanded coefficient or scale ID.
    if (is_term && (key %in% design$ids || key %in% extra)) {
      own_ids <- design$ids[design$terms == key]
      has_own <- all(own_ids %in% ref_keys)
      if (key %in% extra && !(key %in% design$ids)) {
        if (has_own) is_term <- FALSE
      } else {
        owner_term <- design$terms[match(key, design$ids)]
        has_owner <- owner_term %in% ref_keys
        if (has_own && !has_owner) {
          is_term <- FALSE
        } else if (!has_own && !has_owner) {
          .structured_stop(paste0(
            "Ambiguous prior key '", key,
            "' matches both a term and an expanded coefficient ID. Supply expanded = TRUE or explicit per-term keys."
          ))
        }
      }
    }
    if (is_term) {
      ids <- design$ids[design$terms == key]
      assigned <- c(assigned, ids)
    } else if (!key %in% c(design$ids, extra) && identical(law$distribution, "regularized") &&
               is.null(law$factor_law)) {
      if (is.null(law$terms)) {
        if (!is.null(default)) .structured_stop("Only one default shrinkage group is allowed.")
        default <- law
        next
      }
      if (!all(law$terms %in% wanted)) .structured_stop("Unknown shrinkage term.")
      ids <- design$ids[design$terms %in% law$terms]
    }
    if (any(ids %in% names(out))) .structured_stop("A term has multiple prior owners.")
    out[ids] <- rep(list(law), length(ids))
  }
  if (!is.null(default)) {
    ids <- setdiff(design$ids[design$terms != "intercept"], names(out))
    if (!length(ids)) .structured_stop("The default group has no free terms.")
    default$terms <- unique(design$terms[design$ids %in% ids])
    out[ids] <- rep(list(default), length(ids))
  }
  .check_basis_invariance(design, out, if (stated) assigned)
  out
}

.structured_side <- function(design, priors, group, scale, components) {
  ids <- names(priors)
  is_group <- vapply(priors, inherits, logical(1), "structured_law")
  selected <- unique(group[is_group])
  units <- global <- allocation <- list()
  atom <- setNames(rep(FALSE, sum(is_group)), ids[is_group])
  limits <- matrix(rep(c(-Inf, Inf), each = length(atom)), ncol = 2L,
                   dimnames = list(names(atom), c("lower", "upper")))
  if (!length(selected)) return(NULL)
  .design_check(design)
  location <- design
  for (key in selected) {
    which_term <- which(group == key)
    keys <- ids[which_term]
    component <- which(vapply(components, function(root) all(keys %in% root$ids), logical(1)))
    is_scale <- length(component) > 0L || all(keys %in% scale$ids)
    if (length(component)) {
      design <- components[[component]]$design
      prefix <- components[[component]]$prefix
    } else {
      design <- if (is_scale) scale else location
      prefix <- if (is_scale) "scale:" else ""
    }
    term <- substring(key, nchar(prefix) + 1L)
    if (!term %in% setdiff(design$terms, "intercept")) {
      .structured_stop("Bind structured priors to non-intercept location or scale terms.")
    }
    law <- priors[[keys[1L]]]
    if (!setequal(keys, design$ids[design$terms == term]) ||
        !all(vapply(priors[keys], identical, logical(1), law))) {
      .structured_stop("A structured law must cover the entire fitted term.")
    }
    block <- design$columns[keys, , drop = FALSE]
    factors <- intersect(names(design$levels), colnames(block)[block[1L, ] > 0])
    coding <- design$term_contrast[[term]]
    ordered <- law$distribution == "ordered"
    if (ordered) {
      axis <- factors[coding[factors] %in% c("cumulative", "cumulative_levels")]
      if (!length(axis) || any(coding[axis] != law$contrast)) {
        .structured_stop("Each ordered term needs a factor with the matching cumulative contrast.")
      }
      if (is.list(law$allocation) && !identical(names(law$allocation), "alpha") && !all(names(law$allocation) %in% axis)) {
        .structured_stop(paste("The allocations of", key, "name a factor that is not ordered in this term."))
      }
      if (!all(names(law$id) %in% axis)) {
        .structured_stop(paste("The 'id' of", key, "names a factor that is not ordered in this term."))
      }
      # Each column of a polynomial has a total and shares of its own.
      separate <- c(setdiff(factors, axis), .design_wide(design, term))
    } else {
      if (!.structured_positive(law$multiplier)) .structured_stop("Use a positive shrinkage multiplier.")
      # Members can have different inclusion probabilities.
      plain <- function(law) {
        if (inherits(law, "bt_law")) law$weight <- NULL
        law
      }
      members <- if (is.null(law$terms)) term else law$terms
      if (is_scale) members <- paste0(prefix, members)
      if (!key %in% members || !all(members %in% selected) ||
          !all(vapply(priors[ids[group %in% members]], function(x) identical(plain(x), plain(law)), NA))) {
        .structured_stop("All declared group members must share their regularization law.")
      }
      if (any(coding[factors] %in% c("cumulative", "cumulative_levels"))) {
        .structured_stop("Use an ordered prior for a cumulative contrast.")
      }
      if (!is.null(law$contrast) && length(factors) && !law$contrast %in% coding[factors] &&
          !(law$contrast == "treatment" && length(design$promoted[[term]]))) {
        .structured_stop("The shrinkage contrast must match the fitted factor coding.")
      }
      if (law$family == "g" && (length(factors) || is_scale)) {
        .structured_stop("A shared g prior needs location terms of continuous predictors.")
      }
      owner <- match(members[1L], selected)
      global[[as.character(owner)]] <- law
      separate <- factors[coding[factors] %in% c("independent", "treatment")]
    }
    label <- if (length(separate)) apply(block[, separate, drop = FALSE], 1L, paste, collapse = ":") else rep("all", length(keys))
    # The columns of a polynomial are coordinates of one shared g prior.
    if (identical(law$family, "g")) label <- keys
    for (slice in unique(label)) {
      at <- which(label == slice)
      i <- length(units) + 1L
      unit <- list(term = key, ids = keys[at], law = law, scale_component = is_scale,
                   component = unname(component), label = term)
      if (ordered) {
        at <- at[do.call(order, lapply(rev(axis), function(v) block[at, v]))]
        unit$ids <- keys[at]
        # An increment of several ordered factors has the product of their shares.
        fixed <- rep(1, length(at))
        random <- FALSE
        unit$factors <- lapply(axis, function(v) list(axis = v, at = match(block[at, v], sort(unique(block[at, v])))))
        for (k in seq_along(axis)) {
          own <- unit$factors[[k]]
          shares <- .ordered_axis_allocation(law, axis[k], length(axis) > 1L, max(own$at), key)
          shared <- if (is.null(names(law$id))) law$id else if (axis[k] %in% names(law$id)) law$id[[axis[k]]]
          token <- if (!is.null(shared)) paste0(axis[k], "/", shared) else
            paste0("local:", i, if (length(axis) > 1L) paste0(":", axis[k]))
          if (is_scale) token <- paste0(prefix, token)
          if (!is.null(allocation[[token]]) && !identical(allocation[[token]], shares)) {
            .structured_stop("A shared allocation must have a single declaration.")
          }
          allocation[[token]] <- shares
          unit$factors[[k]] <- c(own, list(split = token, owner = match(token, names(allocation)), shared = !is.null(shared)))
          if (is.numeric(shares)) fixed <- fixed * shares[own$at] else random <- TRUE
        }
        bounds <- c(law$total$lower, law$total$upper)
        if (random) bounds <- c(min(0, bounds[1L]), max(0, bounds[2L]))
        for (j in seq_along(unit$ids)) {
          id <- unit$ids[j]
          limits[id, ] <- if (fixed[j] == 0) 0 else bounds * fixed[j]
          atom[id] <- limits[id, 1L] == limits[id, 2L]
        }
      } else {
        unit$owner <- owner
      }
      units[[i]] <- unit
    }
  }
  grams <- list()
  for (k in names(global)) if (global[[k]]$family == "g") {
    own <- vapply(units, function(u) u$law$distribution == "regularized" && u$owner == as.integer(k), NA)
    grams[[k]] <- .shared_gram(location, vapply(units[own], `[[`, "", "ids"))
  }
  list(units = units, globals = global, grams = grams, allocations = allocation,
       ids = names(atom), atom = atom, bounds = limits)
}

# Alternative and null shrinkage pools are independent, even when the
# declarations have identical hyperparameters and group names. Compile
# each pool once, then switch the physical coefficient at its term gate.
.structured_recipe <- function(design, priors, nulls, group, scale = NULL, components = NULL) {
  ids <- names(priors)
  left <- .structured_side(design, priors, group, scale, components)
  is_joint <- vapply(nulls, inherits, logical(1), "structured_law")
  if (any(vapply(nulls[is_joint], function(law) law$distribution == "ordered", logical(1)))) {
    .structured_stop("Ordered predictors require a zero point null on the total.")
  }
  if (any(vapply(nulls[is_joint], function(law) identical(law$family, "g"), logical(1)))) {
    .structured_stop("Terms that share g require a zero point null.")
  }
  right <- if (any(is_joint)) .structured_side(design, setNames(nulls[ids], ids), group, scale, components)
  if (is.null(left) && is.null(right)) return(NULL)
  selected <- unique(group[ids %in% c(left$ids, right$ids)])
  keys <- ids[group %in% selected]
  mass <- setNames(rep(1, length(selected)), selected)
  atom <- vapply(priors[keys], function(law) law$distribution == "point", logical(1))
  bounds <- matrix(rep(c(-Inf, Inf), each = length(keys)), ncol = 2L,
                   dimnames = list(keys, c("lower", "upper")))
  if (!is.null(left)) {
    atom[left$ids] <- left$atom
    bounds[left$ids, ] <- left$bounds
  }
  dual <- character()
  for (term in selected) {
    block <- ids[group == term]
    if (!any(block %in% names(nulls))) next
    if (!all(block %in% names(nulls))) .structured_stop("A gate must cover the complete term.")
    odds <- unique(vapply(block, function(id) {
      stats::plogis(log(priors[[id]]$weight) - log(nulls[[id]]$weight))
    }, 0))
    if (length(odds) != 1L || !is.finite(odds) || odds <= 0 || odds >= 1) {
      .structured_stop("Use a single representable gate probability for the whole term.")
    }
    mass[term] <- odds
    zero <- function(law) law$distribution == "point" && law$lower == 0
    if (!all(vapply(nulls[block], zero, logical(1)))) {
      if (identical(priors[[block[1L]]]$family, "g")) .structured_stop("Terms that share g require a zero point null.")
      if (priors[[block[1L]]]$distribution == "ordered") {
        .structured_stop("Ordered predictors require a zero point null on the total.")
      }
      dual <- c(dual, block)
    }
  }
  globals <- left$globals
  units <- left$units
  if (!is.null(right)) {
    offset <- length(selected)
    names(right$globals) <- as.character(as.integer(names(right$globals)) + offset)
    globals <- c(globals, right$globals)
    for (unit in right$units) {
      unit$null <- TRUE
      unit$owner <- unit$owner + offset
      units[[length(units) + 1L]] <- unit
    }
  }
  sides <- list(alternative = priors[setdiff(dual, left$ids)], null = nulls[setdiff(dual, right$ids)])
  list(units = units, globals = globals, grams = left$grams, allocations = left$allocations, inclusion = mass,
       ids = keys, atom = atom, bounds = bounds, dual = dual, scalar = sides)
}

.structured_plan <- function(design, priors, nulls, nodes, group, scale = NULL, components = NULL) {
  recipe <- .structured_recipe(design, priors, nulls, group, scale, components)
  if (is.null(recipe)) {
    return(list(code = character(), data = list(), monitor = character(), ids = character(),
                gates = character(), inclusion = numeric(), atom = logical(), bounds = NULL, units = list()))
  }
  if (length(nodes) != length(priors)) .structured_stop("Supply one scalar node per prior.")
  names(nodes) <- names(priors)
  code <- character()
  monitor <- character()
  data <- list()
  gated <- names(recipe$inclusion)[recipe$inclusion < 1]
  gates <- if (length(gated)) setNames(paste0("bsGate", seq_along(gated)), gated) else character()
  for (key in gated) {
    code <- c(code, sprintf("%s ~ dbern(%s)", gates[[key]], .law_number(recipe$inclusion[[key]])))
  }
  sides <- list(alternative = nodes, null = nodes)
  if (length(recipe$dual)) {
    ids <- recipe$dual
    for (side in names(sides)) {
      sides[[side]][ids] <- paste0("bs", side, seq_along(ids))
      for (id in names(recipe$scalar[[side]])) {
        code <- c(code, bt_law_jags(recipe$scalar[[side]][[id]], sides[[side]][[id]]))
      }
    }
    selector <- gates[group[match(ids, names(nodes))]]
    code <- c(code, sprintf("%s <- %s * %s + (1 - %s) * %s", nodes[ids], selector,
                            sides$alternative[ids], selector, sides$null[ids]))
  }
  for (k in names(recipe$globals)) {
    law <- recipe$globals[[k]]
    global <- paste0("bsGlobal", k)
    if (law$family == "g") {
      node <- paste0("bsG", k)
      members <- rownames(recipe$grams[[k]])
      data[[paste0("bsGram", k)]] <- as.numeric(recipe$grams[[k]])
      code <- c(code, if (is.numeric(law$g)) paste(node, "<-", .law_number(law$g)) else bt_law_jags(law$g, node),
                sprintf("%s <- sqrt(%s)", global, node),
                sprintf("bsJoint%s <- btgram(bsOpen%s[1:%d],bsGram%s)", k, k, length(members), k))
      monitor[paste0("regularization_scale[", k, "]")] <- global
      next
    }
    value <- if (is.numeric(law$scale)) {
      paste(global, "<-", .law_number(law$scale))
    } else bt_law_jags(law$scale, global)
    code <- c(code, value)
    monitor[paste0("regularization_scale[", k, "]")] <- global
    if (!is.null(law$slab_scale)) {
      slab <- paste0("bsSlab", k)
      slab_law <- prior("invgamma", list(law$slab_df / 2, law$slab_scale^2 * law$slab_df / 2))
      code <- c(code, bt_law_jags(slab_law, slab))
      monitor[paste0("regularization_slab[", k, "]")] <- slab
    }
  }
  for (k in seq_along(recipe$allocations)) {
    shares <- recipe$allocations[[k]]
    if (is.numeric(shares)) next
    size <- length(shares$alpha)
    if (min(shares$alpha) < .5) {
      # Sparse Dirichlet shares can round to zero/one on the physical scale.
      # Sample the logits of independent stick-breaking Beta ratios.
      for (j in seq_len(size - 1L)) {
        logit_node <- sprintf("bsStickLogit%dC%d", k, j)
        stick_law <- prior("beta", list(shares$alpha[j], sum(shares$alpha[(j + 1L):size])))
        code <- c(code, .beta_logit_code(logit_node, stick_law))
        monitor[sprintf("ordered_logit_%d[%d]", k, j)] <- logit_node
        share_node <- sprintf("bsShare%dC%d", k, j)
        rem_node <- sprintf("bsRem%dC%d", k, j)
        if (j == 1L) {
          code <- c(code,
                    sprintf("%s <- ilogit(%s)", share_node, logit_node),
                    sprintf("%s <- ilogit(-(%s))", rem_node, logit_node))
        } else {
          prev_rem <- sprintf("bsRem%dC%d", k, j - 1L)
          code <- c(code,
                    sprintf("%s <- %s * ilogit(%s)", share_node, prev_rem, logit_node),
                    sprintf("%s <- %s * ilogit(-(%s))", rem_node, prev_rem, logit_node))
        }
        monitor[sprintf("ordered_share_%d[%d]", k, j)] <- share_node
      }
      last_share <- sprintf("bsShare%dC%d", k, size)
      code <- c(code, sprintf("%s <- bsRem%dC%d", last_share, k, size - 1L))
      monitor[sprintf("ordered_share_%d[%d]", k, size)] <- last_share
    } else {
      data[[paste0("bsAlpha", k)]] <- shares$alpha
      code <- c(code, sprintf("bsSplit%d[1:%d] ~ ddirch(bsAlpha%d[])", k, size, k))
      for (j in seq_len(size)) {
        node <- sprintf("bsShare%dC%d", k, j)
        code <- c(code, sprintf("%s <- bsSplit%d[%d]", node, k, j))
        monitor[sprintf("ordered_share_%d[%d]", k, j)] <- node
      }
    }
  }
  for (i in seq_along(recipe$units)) {
    unit <- recipe$units[[i]]
    law <- unit$law
    size <- length(unit$ids)
    target <- if (isTRUE(unit$null)) sides$null else sides$alternative
    gated_here <- unit$term %in% gated && !unit$ids[1L] %in% recipe$dual
    gate <- if (gated_here) gates[[unit$term]] else "1"
    if (law$distribution == "ordered") {
      raw <- paste0("bsRawTotal", i)
      total <- paste0("bsTotal", i)
      code <- c(code, bt_law_jags(law$total, raw), sprintf("%s <- %s * %s", total, gate, raw))
      label <- sprintf("ordered_total[%d]", i)
      monitor[label] <- total
      unit$total <- label
      product <- total
      for (k in seq_along(unit$factors)) {
        own <- unit$factors[[k]]
        shares <- recipe$allocations[[own$split]]
        count <- max(own$at)
        if (is.numeric(shares)) {
          own$fixed <- shares
          split <- vapply(shares, .law_number, "")
        } else {
          own$shares <- sprintf("ordered_share_%d[%d]", own$owner, seq_len(count))
          if (min(shares$alpha) < .5) own$logits <- sprintf("ordered_logit_%d[%d]", own$owner, seq_len(count - 1L))
          split <- monitor[own$shares]
        }
        product <- paste(product, "*", split[own$at])
        unit$factors[[k]] <- own
      }
      # The allocation of the only ordered factor is that of the unit.
      if (length(unit$factors) == 1L) unit <- .ordered_axis_unit(unit, unit$factors[[1L]])
      code <- c(code, paste(nodes[unit$ids], "<-", product))
    } else {
      global <- paste0("bsGlobal", unit$owner)
      if (law$family == "g") {
        j <- match(unit$ids, rownames(recipe$grams[[as.character(unit$owner)]]))
        z <- sprintf("bsZ%dC1", i)
        code <- c(code, sprintf("%s ~ dnorm(0,1)", z), sprintf("bsOpen%d[%d] <- %s * %s", unit$owner, j, gate, z),
                  sprintf("%s <- %s * bsJoint%d[%d]", nodes[[unit$ids]],
                          if (law$multiplier != 1) paste(global, "*", .law_number(law$multiplier)) else global, unit$owner, j))
        next
      }
      scale <- paste0("bsScale", i)
      if (law$family == "ridge") {
        scale <- global
      } else {
        local <- paste0("bsLocal", i)
        if (law$family == "lasso") {
          code <- c(code, sprintf("%s ~ dgamma(%s, 0.5)", local, .law_number((size + 1) / 2)),
                    sprintf("%s <- %s * sqrt(%s)", scale, global, local))
        } else {
          code <- c(code, sprintf("%s ~ dt(0, 1, 1) T(0,)", local))
          product <- sprintf("(%s * %s)", global, local)
          sd <- if (is.null(law$slab_scale)) product else
            sprintf("1 / sqrt(1 / bsSlab%d + pow(%s, -2))", unit$owner, product)
          code <- c(code, sprintf("%s <- %s", scale, sd))
        }
        monitor[sprintf("regularization_local[%d]", i)] <- local
      }
      if (law$multiplier != 1) scale <- paste(scale, "*", .law_number(law$multiplier))
      for (j in seq_len(size)) {
        z <- sprintf("bsZ%dC%d", i, j)
        code <- c(code, sprintf("%s ~ dnorm(0,1)", z),
                  sprintf("%s <- %s * %s * %s", target[[unit$ids[j]]], gate, scale, z))
      }
    }
    recipe$units[[i]] <- unit
  }
  c(list(code = code, data = data, monitor = monitor, gates = gates), recipe)
}

# SD of the coefficients of the regularized unit i given its recorded scales
.structured_sd <- function(unit, i, x) {
  law <- unit$law
  sd <- x[, sprintf("regularization_scale[%d]", unit$owner)]
  if (law$family != "ridge") {
    local <- x[, sprintf("regularization_local[%d]", i)]
    sd <- sd * if (law$family == "lasso") sqrt(local) else local
    if (!is.null(law$slab_scale)) sd <- 1 / sqrt(1 / x[, sprintf("regularization_slab[%d]", unit$owner)] + sd^-2)
  }
  sd * law$multiplier
}

# A monitor's structural status does not depend on observed values.
# This is shared by direct prior and posterior populations.
.structured_masks <- function(plan, events) {
  mask <- matrix(FALSE, nrow(events), length(plan$monitor),
                 dimnames = list(NULL, names(plan$monitor)))
  for (k in names(plan$globals)) {
    law <- plan$globals[[k]]
    mask[, paste0("regularization_scale[", k, "]")] <- is.numeric(if (law$family == "g") law$g else law$scale)
  }
  for (unit in plan$units) {
    if (unit$law$distribution == "ordered") {
      mask[, unit$total] <- !events[, unit$term] | unit$law$total$distribution == "point"
    }
  }
  mask
}

# Prior simulation traverses the bound units, drawing each owner once.
# Shares are recorded even when the total happens to be zero.
#' @rdname structured-laws
#' @order 3
bt_structured_rng <- function(design, priors, n, nulls = list()) {
  if (!.draw_integer(n, 1L)) .structured_stop("Use a positive integer number of draws.")
  expanded <- bt_expand_priors(design, priors)
  if (length(nulls)) nulls <- bt_expand_priors(design, nulls)
  rows <- intersect(design$ids, names(expanded))
  if (!all(names(expanded) %in% rows) || !all(names(nulls) %in% rows)) {
    .structured_stop("Prior simulations must refer to declared design coordinates.")
  }
  plan <- .structured_plan(design, expanded[rows], nulls, paste0("p", seq_along(rows)),
                           design$terms[match(rows, design$ids)])
  if (!length(plan$ids)) .structured_stop("Specify at least one structured prior.")
  x <- .structured_simulation(plan, stats::setNames(design$terms, design$ids), n)
  bt_draws(x$values, events = x$events, atoms = x$atoms)
}

# Joint draws of the coordinates of a structured plan and of its monitors.
# 'groups' names the gate of each coordinate, and 'gates' has given states of
# these gates, which are otherwise independent.
.structured_simulation <- function(plan, groups, n, gates = NULL) {
  labels <- c(plan$ids, names(plan$monitor))
  x <- matrix(NA_real_, n, length(labels), dimnames = list(NULL, labels))
  atom <- matrix(NA, n, length(labels), dimnames = list(NULL, labels))
  events <- matrix(TRUE, n, length(plan$inclusion), dimnames = list(NULL, names(plan$inclusion)))
  for (key in names(plan$gates)) {
    events[, key] <- if (key %in% colnames(gates)) gates[, key] else stats::rbinom(n, 1, plan$inclusion[[key]]) == 1
  }
  if (length(plan$monitor)) atom[, names(plan$monitor)] <- .structured_masks(plan, events)
  for (k in names(plan$globals)) {
    law <- plan$globals[[k]]
    id <- paste0("regularization_scale[", k, "]")
    x[, id] <- if (law$family == "g") sqrt(if (is.numeric(law$g)) law$g else bt_rng(law$g, n)) else
      if (is.numeric(law$scale)) law$scale else bt_rng(law$scale, n)
    if (!is.null(law$slab_scale)) {
      id <- paste0("regularization_slab[", k, "]")
      x[, id] <- bt_rng(prior("invgamma", list(law$slab_df / 2, law$slab_scale^2 * law$slab_df / 2)), n)
    }
  }
  for (k in seq_along(plan$allocations)) {
    shares <- plan$allocations[[k]]
    if (is.numeric(shares)) next
    alpha <- shares$alpha
    size <- length(alpha)
    cols <- sprintf("ordered_share_%d[%d]", k, seq_len(size))
    if (min(alpha) < .5) {
      # Simulate independent stick-breaking Beta logits in log space via
      # G(a + 1) * U^(1/a) so tiny shapes never underflow to zero.
      draw_log_gamma <- function(shape) {
        if (shape < .5) {
          log(stats::rgamma(n, shape = shape + 1)) + log(stats::runif(n)) / shape
        } else {
          g <- stats::rgamma(n, shape = shape)
          if (any(g <= 0) || any(!is.finite(g))) {
            .structured_stop("The Dirichlet shares cannot be represented. Check the concentrations.")
          }
          log(g)
        }
      }
      rem <- rep(1, n)
      for (j in seq_len(size - 1L)) {
        logit_val <- draw_log_gamma(alpha[j]) - draw_log_gamma(sum(alpha[(j + 1L):size]))
        if (any(!is.finite(logit_val))) {
          .structured_stop("The Dirichlet shares cannot be represented. Check the concentrations.")
        }
        x[, sprintf("ordered_logit_%d[%d]", k, j)] <- logit_val
        x[, cols[j]] <- rem * stats::plogis(logit_val)
        rem <- rem * stats::plogis(-logit_val)
      }
      x[, cols[size]] <- rem
    } else {
      raw <- matrix(stats::rgamma(n * size, shape = rep(alpha, each = n)), nrow = n)
      if (any(raw <= 0) || any(!is.finite(rowSums(raw)))) {
        .structured_stop("The Dirichlet shares cannot be represented. Check the concentrations.")
      }
      x[, cols] <- raw / rowSums(raw)
    }
  }
  for (side in names(plan$scalar)) {
    for (id in names(plan$scalar[[side]])) {
      keep <- events[, groups[[id]]] == (side == "alternative")
      law <- plan$scalar[[side]][[id]]
      x[keep, id] <- bt_rng(law, n)[keep]
      atom[keep, id] <- law$distribution == "point"
    }
  }
  for (k in names(plan$grams)) {
    G <- plan$grams[[k]]
    ids <- rownames(G)
    open <- events[, groups[ids], drop = FALSE]
    scale <- x[, paste0("regularization_scale[", k, "]")] * plan$globals[[k]]$multiplier
    if (any(!is.finite(scale) | scale <= 0)) .structured_stop("Unrepresentable shrinkage scale.")
    x[, ids] <- 0
    for (rows in split(seq_len(n), apply(open + 0, 1L, paste, collapse = ""))) {
      use <- which(open[rows[1L], ])
      if (!length(use)) next
      z <- matrix(stats::rnorm(length(rows) * length(use)), length(rows))
      x[rows, ids[use]] <- .gram_whiten(z, G[use, use, drop = FALSE]) * scale[rows]
    }
    atom[, ids] <- !open
  }
  for (i in seq_along(plan$units)) {
    unit <- plan$units[[i]]
    law <- unit$law
    if (identical(law$family, "g")) next
    on <- events[, unit$term]
    ids <- unit$ids
    size <- length(ids)
    if (law$distribution == "ordered") {
      total <- bt_rng(law$total, n) * on
      x[, unit$total] <- total
      x[, ids] <- total * .ordered_shares(unit, x)
    } else {
      if (law$family != "ridge") {
        x[, sprintf("regularization_local[%d]", i)] <- if (law$family == "lasso") stats::rgamma(n, (size + 1) / 2, rate = .5) else
          abs(stats::rcauchy(n))
      }
      sd <- .structured_sd(unit, i, x)
      if (any(!is.finite(sd) | sd <= 0)) .structured_stop("Unrepresentable shrinkage scale.")
      sample <- matrix(stats::rnorm(n * size), n, size) * sd
      if (ids[1L] %in% plan$dual) {
        keep <- if (isTRUE(unit$null)) !on else on
        x[keep, ids] <- sample[keep, , drop = FALSE]
        atom[keep, ids] <- FALSE
        next
      }
      x[, ids] <- sample * on
    }
    atom[, ids] <- !on | matrix(plan$atom[ids], n, size, byrow = TRUE)
  }
  list(values = x, events = events, atoms = atom)
}

#' @rdname structured-laws
#' @order 4
bt_structured_draws <- function(fit, term, quantity = c("coefficients", "levels", "total", "allocation", "sd"),
                                conditional = FALSE) {
  .require_fit(fit)
  quantity <- match.arg(quantity)
  if (!is.character(term) || length(term) != 1L || is.na(term) || !is.logical(conditional) ||
      length(conditional) != 1L || is.na(conditional)) .structured_stop("Select one fitted term and event.")
  plan <- fit$model$structured
  units <- Filter(function(unit) unit$term == term, plan$units)
  if (!length(units)) .structured_stop("No structured term with this name.")
  source <- bt_samples(fit$population, event = if (conditional) term)
  read <- function(ids) as.matrix(bt_samples(source, ids))
  is_scale <- units[[1L]]$scale_component
  design <- if (is_scale) fit$model$scale else fit$model$design
  if (length(units[[1L]]$component)) design <- fit$model$component_scales[[units[[1L]]$component]]$design
  label <- units[[1L]]$label
  ids <- design$ids[design$terms == label]
  if (quantity == "coefficients") return(read(ids))
  if (quantity == "sd") {
    own <- Filter(function(i) plan$units[[i]]$term == term && !isTRUE(plan$units[[i]]$null), seq_along(plan$units))
    if (!all(vapply(plan$units[own], function(u) isTRUE(u$law$family %in% c("ridge", "lasso", "horseshoe")), NA))) {
      .structured_stop("Only the coefficients of prior_regularized() have a standard deviation.")
    }
    x <- as.matrix(source)
    on <- if (term %in% colnames(fit$events)) fit$events[, term] else rep(TRUE, nrow(fit$events))
    out <- vapply(own, function(i) .structured_sd(plan$units[[i]], i, x), numeric(nrow(x)))
    out <- matrix(out, nrow(x), dimnames = list(NULL, if (length(own) > 1L) paste0(term, "[", seq_along(own), "]") else term))
    return(if (conditional) out else out * on)
  }
  if (quantity == "levels") {
    axes <- names(design$levels)[names(design$levels) %in% strsplit(label, ":", fixed = TRUE)[[1L]]]
    if (!length(axes)) return(read(ids))
    # The levels have one effect for each column of a polynomial.
    wide <- .design_wide(design, label)
    cells <- expand.grid(c(design$levels[axes], design$numeric[wide]), stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    W <- matrix(1, nrow(cells), length(ids))
    for (axis in axes) {
      level <- match(cells[[axis]], design$levels[[axis]])
      W <- W * design$contrasts[[axis]][level, design$columns[ids, axis], drop = FALSE]
    }
    for (axis in wide) W <- W * outer(match(cells[[axis]], design$numeric[[axis]]), design$columns[ids, axis], "==")
    colnames(W) <- ids
    result <- bt_project(fit, W, conditional = conditional, event = term)$values
    colnames(result) <- paste0(term, "[", do.call(paste, c(as.list(cells), sep = ",")), "]")
    return(result)
  }
  if (units[[1L]]$law$distribution != "ordered") .structured_stop("Only ordered terms have totals and shares.")
  if (quantity == "total") return(read(vapply(units, function(x) x$total, "")))
  shares <- lapply(units, function(u) lapply(u$factors, function(own) {
    if (!is.null(own$shares)) return(read(own$shares))
    matrix(own$fixed, nrow(bt_sample_info(source)), length(own$fixed), byrow = TRUE,
           dimnames = list(NULL, if (length(u$factors) == 1L) u$ids else sprintf("%s[%d]", own$axis, seq_along(own$fixed))))
  }))
  do.call(cbind, unlist(shares, recursive = FALSE))
}

# A complete ordered level is the stored total. Adding its constituent
# increments in floating point can manufacture many nearby pseudo-atoms.
# Collapse any share-independent unit before evaluating the linear map.
.structured_projection <- function(fit, weights, keep, values, atoms) {
  ordered <- Filter(function(unit) unit$law$distribution == "ordered", fit$model$structured$units)
  if (!length(ordered)) return(list(values = values, atom = atoms))
  total_ids <- vapply(ordered, function(u) u$total, "")
  ids <- c(colnames(weights), total_ids)
  block <- bt_samples(fit$population, ids, event = keep)
  raw <- as.matrix(block)
  mask <- bt_sample_masks(block)$atom
  for (j in seq_len(nrow(weights))) {
    multiplier <- setNames(numeric(length(ids)), ids)
    multiplier[colnames(weights)] <- weights[j, ]
    constants <- list()
    for (unit in ordered) {
      use <- intersect(unit$ids, colnames(weights))
      if (!length(use)) next
      reduced <- bt_ordered_contrast(unit, multiplier)
      w <- reduced$weights
      if (!length(reduced$unit$factors)) {
        multiplier[unit$total] <- w
      } else if (unit$law$total$distribution == "point" && length(reduced$unit$factors) == 1L) {
        # Fixed totals sharing the same random allocation can cancel.
        key <- reduced$unit$split
        add <- outer(raw[, unit$total], w)
        constants[[key]] <- if (is.null(constants[[key]])) add else constants[[key]] + add
      } else next
      multiplier[use] <- 0
    }
    active <- which(multiplier != 0)
    values[, j] <- raw[, active, drop = FALSE] %*% multiplier[active]
    atoms[, j] <- rowSums(!mask[, active, drop = FALSE]) == 0L
    if (any(atoms[, j])) {
      ar <- which(atoms[, j])
      values[ar, j] <- .exact_dot_matrix(raw[ar, active, drop = FALSE], multiplier[active])
    }
    for (key in names(constants)) {
      contribution <- constants[[key]]
      fixed <- rowSums(contribution != contribution[, 1L]) == 0L
      values[fixed, j] <- values[fixed, j] + contribution[fixed, 1L]
      if (any(!fixed)) {
        own <- Filter(function(own) own$split == key, unlist(lapply(ordered, `[[`, "factors"), recursive = FALSE))[[1L]]
        share <- as.matrix(bt_samples(fit$population, own$shares, event = keep))
        values[!fixed, j] <- values[!fixed, j] + rowSums(contribution * share)[!fixed]
        atoms[!fixed, j] <- FALSE
      }
    }
  }
  list(values = values, atom = atoms)
}

# The draws of the shares of a unit's increments
.ordered_shares <- function(unit, draws) {
  Reduce(`*`, lapply(unit$factors, function(own) {
    if (is.null(own$shares)) return(matrix(own$fixed[own$at], nrow(draws), length(own$at), byrow = TRUE))
    draws[, own$shares[own$at], drop = FALSE]
  }))
}

# A unit whose increments are those of one ordered factor
.ordered_axis_unit <- function(unit, own) {
  unit$factors <- list(own)
  unit[c("axis", "split", "owner", "fixed", "shares", "logits")] <- NULL
  own$at <- NULL
  unit[names(own)] <- own
  unit
}

# A contrast of the increments of a unit as weights of the shares of the ordered
# factors that it depends on. A factor whose shares are fixed or all have the
# same weight drops out. Without any factor left, the contrast is a multiple of
# the total, including at a structural zero.
#' @rdname structured-laws
#' @order 5
bt_ordered_contrast <- function(unit, weights) {
  if (!is.list(unit) || !identical(unit$law$distribution, "ordered") || !is.numeric(weights) || !.valid_ids(names(weights))) {
    .structured_stop("Use a unit of an ordered term and weights named by its increments.")
  }
  factors <- unit$factors
  w <- numeric(length(unit$ids))
  use <- intersect(unit$ids, names(weights))
  w[match(use, unit$ids)] <- weights[use]
  # The increments are in the order of an array with the first factor fastest.
  w <- array(w, vapply(factors, function(own) max(own$at), 0L))
  k <- 1L
  while (k <= length(factors)) {
    size <- dim(w)
    rows <- matrix(aperm(w, c(k, seq_along(size)[-k])), size[k])
    own <- if (all(rows == rep(rows[1L, ], each = size[k]))) rows[1L, ] else
      if (!is.null(factors[[k]]$fixed)) apply(rows, 2L, .exact_sum_prods, factors[[k]]$fixed)
    if (is.null(own)) {
      k <- k + 1L
      next
    }
    factors <- factors[-k]
    w <- if (length(factors)) array(own, size[-k]) else own
    # The weights of the other factors can be equal now.
    k <- 1L
  }
  unit$factors <- factors
  if (length(factors) == 1L) unit <- .ordered_axis_unit(unit, factors[[1L]])
  list(weights = as.numeric(w), size = dim(w), unit = unit)
}

# For any fixed totals the contrast is linear in each simplex. Its extrema
# lie at vertices. Terms sharing a simplex must use the SAME vertex.
.structured_limits <- function(model, parts) {
  units <- Filter(function(unit) {
    unit$law$distribution == "ordered" && any(unit$ids %in% names(parts$weights))
  }, model$structured$units)
  lower <- upper <- numeric(nrow(parts$open))
  ids <- unlist(lapply(units, `[[`, "ids"))
  reduced <- lapply(units, bt_ordered_contrast, weights = parts$weights)
  splits <- lapply(reduced, function(x) vapply(x$unit$factors, `[[`, "", "split"))
  # Units that share a simplex, also through another unit, belong together.
  group <- seq_along(units)
  for (name in unique(unlist(splits))) {
    linked <- group[vapply(splits, function(x) name %in% x, NA)]
    group[group %in% linked] <- min(linked)
  }
  for (g in unique(group)) {
    members <- reduced[group == g]
    names <- unique(unlist(splits[group == g]))
    sizes <- integer()
    for (x in members) sizes[vapply(x$unit$factors, `[[`, "", "split")] <- x$size
    vertices <- expand.grid(lapply(sizes[names], seq_len), KEEP.OUT.ATTRS = FALSE)
    count <- max(1L, nrow(vertices))
    lo <- hi <- matrix(0, length(lower), count)
    for (x in members) {
      own <- vapply(x$unit$factors, `[[`, "", "split")
      w <- if (length(own)) array(x$weights, x$size)[as.matrix(vertices[own])] else rep(x$weights, count)
      interval <- c(x$unit$law$total$lower, x$unit$law$total$upper)
      extrema <- vapply(w, function(x) {
        if (x == 0) c(0, 0) else range(x * interval)
      }, numeric(2))
      on <- parts$open[, x$unit$term]
      lo[on, ] <- sweep(lo[on, , drop = FALSE], 2L, extrema[1L, ], .sum_ends)
      hi[on, ] <- sweep(hi[on, , drop = FALSE], 2L, extrema[2L, ], .sum_ends)
    }
    lower <- .sum_ends(lower, apply(lo, 1L, min))
    upper <- .sum_ends(upper, apply(hi, 1L, max))
  }
  list(lower = lower, upper = upper, ids = as.character(ids))
}
