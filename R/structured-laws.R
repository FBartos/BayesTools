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
# See `prior_ordered()` for default and single-increment allocations.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Signed totals and monotone increments
#'
#' `.structured_side()` binds this law to an ordered term. `.structured_plan()`
#' and `.structured_simulation()` use the same allocation owners.
#'
#' @section Model and estimand of ordered effects:
#' In each slice let \eqn{T} have the proper scalar law `total`, independently
#' of the allocations. Each ordered axis \eqn{a} has fixed fractions or a
#' Dirichlet vector \eqn{p_a} with positive concentrations. For a vector of
#' length \eqn{K}, relative to its first \eqn{K-1} fractions, the density is
#' \deqn{f(p)=\frac{\Gamma(\sum_j\alpha_j)}{\prod_j\Gamma(\alpha_j)}\prod_{j=1}^K p_j^{\alpha_j-1},\qquad p_j>0,\quad\sum_j p_j=1.}
#' Distinct owners are independent. Matching `id` on the same axis in the
#' same predictor shares the allocation. Given term gate \eqn{D}, the fitted
#' increment and unshifted effect at ordered levels \eqn{\ell} are
#' \deqn{\beta_j=DT\prod_a p_{a,j_a},\qquad F(\ell)=DT\prod_a\sum_{j_a\le\ell_a-h}p_{a,j_a}.}
#' Here \eqn{h=1} for cumulative coding and \eqn{h=0} for cumulative levels.
#'
#' @section Derivation:
#' 1. A cumulative column of `.design_codes()` switches on at level
#'    \eqn{j_a+h}. Summing the increments over this rectangle factors into
#'    the displayed product. Each last-level sum is one, so the top corner
#'    gives the gated total, even for a negative effect.
#' 2. `.structured_side()` gives each combination of other factor columns and
#'    multi-column numeric coordinates its own total. `own$at` indexes the
#'    corresponding fraction. A single increment has mass one at share one.
#'    Otherwise the default \eqn{\alpha_j=1} gives density \eqn{(K-1)!}.
#' 3. For an open gate multiply the fixed shares into `fixed`. Any remaining
#'    random product has support closure \eqn{[0,1]}. Thus for total endpoints
#'    \eqn{L,U} and fixed product \eqn{c>0}, `limits` are \eqn{c[L,U]} for
#'    fixed allocations or \eqn{c[\min(0,L),\max(0,U)]} otherwise.
#'    A zero factor fixes the increment at zero.
#'
#' @section What must not change:
#' The allocation survives a zero total. The product of axis shares generally
#' has fewer free coordinates than a simplex over all cells.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R` and `maths/checks/factor-maps-structured.wl`.
#'
#' @param total Law of the signed total.
#' @param allocation Fractions or Dirichlet concentrations, optionally by axis.
#' @param contrast Cumulative coding convention.
#' @param id Optional shared allocation identifiers.
#' @param prior_weights Weight of the open branch.
#' @return An ordered prior declaration, before binding the levels.
#' @name prior_ordered
#' @noRd
NULL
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
#' The contrasts of a term decide which priors `bt_expand_priors()` accepts for it.
#' Terms with mean-difference or orthonormal contrasts need [prior_factor()] with an
#' `"mnormal"`, `"mt"` or `"mcauchy"` distribution, terms with treatment or
#' independent contrasts a univariate prior. This includes factors with two
#' levels and interactions with numeric predictors. Priors are never converted.
#' A point at zero, a flat \code{\link{prior_jeffreys}} and [prior_regularized()]
#' are defined for all of these contrasts. Other univariate and multivariate
#' priors are refused with a `BayesTools_contrast_prior` condition. The model
#' itself refuses [prior_ordered()] without a cumulative contrast, [prior_g()]
#' for a factor, and a Dirichlet prior of coefficients.
#'
#' An interaction of factors with both kinds of contrasts also accepts a
#' univariate normal prior with mean zero. If all its centered factors have two
#' levels, any univariate prior that is symmetric about zero is accepted. Each
#' coordinate of a [bt_mixture()] has its own component, so that a mixture needs
#' centered factors with two levels. Other priors of these terms depend on the
#' order of the levels and are refused with a `BayesTools_basis_dependent_prior` condition.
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
#' @aliases structured-laws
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Shared shrinkage within a coefficient group
#'
#' `.structured_sd()` computes the conditional scale also used by
#' `.structured_plan()` and `.structured_bridge()`.
#'
#' @section Model and estimand of regularized coefficients:
#' Given a positive group scale \eqn{\tau} (fixed or drawn from `scale`),
#' a unit of dimension \eqn{d} has coefficients \eqn{\beta=s z}, with
#' independent standard normal entries in \eqn{z}. Write \eqn{m} for the
#' law's `multiplier` (initially one). The density in fitted coordinates is
#' \deqn{p(\beta\mid s)=(2\pi s^2)^{-d/2}\exp[-\|\beta\|^2/(2s^2)].}
#' Ridge has \eqn{s=m\tau}. Group lasso has marginal density conditional on
#' \eqn{\tau} proportional to \eqn{\exp[-\|\beta\|/(m\tau)]}. A horseshoe
#' uses a local half-Cauchy scale and optionally a shared Student slab.
#'
#' @section Derivation:
#' 1. For lasso let `local` be \eqn{V>0} with density
#'    \eqn{2^{-a}V^{a-1}e^{-V/2}/\Gamma(a)}, \eqn{a=(d+1)/2}.
#'    With \eqn{s=m\tau\sqrt V} the Gaussian Jacobian leaves the power
#'    \eqn{a-1-d/2=-1/2}. Writing \eqn{r=\|\beta\|/(m\tau)} gives
#'    \deqn{\int_0^\infty v^{-1/2}e^{-(v+r^2/v)/2}\,dv=\sqrt{2\pi}e^{-r}.}
#'    Hence the normalized density is
#'    \deqn{p(\beta\mid\tau)=\frac{e^{-r}}{2^d\pi^{(d-1)/2}\Gamma((d+1)/2)(m\tau)^d}.}
#' 2. For horseshoe `local` is \eqn{\lambda>0} with density
#'    \eqn{2/[\pi(1+\lambda^2)]}. Set \eqn{u=\tau\lambda}.
#'    With slab degrees of freedom \eqn{\nu} and scale \eqn{c}, the group
#'    draws one variance \eqn{H>0} with inverse gamma density
#'    \deqn{p(H)=b^a H^{-a-1}e^{-b/H}/\Gamma(a),\qquad a=\nu/2,\quad b=\nu c^2/2.}
#'    Adding precisions gives \eqn{s=m(u^{-2}+H^{-1})^{-1/2}}.
#'    Without a slab, \eqn{s=m\,u}.
#' 3. Each treatment or indicator column combination defines a unit.
#'    Centered factor and polynomial coordinates within it share `local`.
#'    Conditional Gaussian normalization follows from \eqn{|d\beta/dz|=s^d}.
#'
#' @section What must not change:
#' Keep the gamma rate one half, the slab on the variance scale and the
#' multiplier outside the slab adjustment. Different units share their
#' group's global draws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/factor-maps-structured.wl` and `tests/testthat/test-structured-laws.R`.
#'
#' @param family Ridge, lasso or horseshoe.
#' @param scale Global SD parameter or its positive law.
#' @param terms Group members, if specified.
#' @param slab_scale,slab_df Optional slab scale and degrees of freedom.
#' @param contrast Optional factor coding.
#' @return A regularization declaration.
#' @name prior_regularized
#' @noRd
NULL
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior for the included continuous predictors
#'
#' `.shared_gram()` supplies the metric for simulation, JAGS and the bridge.
#'
#' @section Model and estimand of the shared g prior:
#' Condition on included indices \eqn{S}, positive \eqn{g} and residual SD
#' unit \eqn{\sigma}. For their fitted design \eqn{X_S} with \eqn{n} rows set
#' \deqn{X_c=(I-\mathbf1\mathbf1^\top/n)X_S,\quad G=X_c^\top X_c/n.}
#' In residual units the active vector has law
#' \eqn{\beta_S\sim N_d(0,s^2 G^{-1})} with \eqn{d=|S|},
#' \eqn{s=m\sqrt g} and rescaling multiplier \eqn{m=1} by default.
#' Other members are zero. The slope contribution uses \eqn{\sigma\beta_S}.
#'
#' @section Derivation:
#' 1. `.shared_gram()` subtracts column means before the cross-product.
#'    Taking the principal submatrix for `use` gives exactly the Gram matrix
#'    of this model because centering acts separately on each column.
#' 2. Write \eqn{G=R^\top R} for the upper Cholesky factorization.
#'    `.gram_whiten()` solves \eqn{R\beta_S=sz} for standard normal \eqn{z}.
#'    Thus \eqn{\mathrm{Cov}(\beta_S)=s^2R^{-1}R^{-\top}}. The inverse
#'    `.gram_color()` acts on \eqn{\beta_S/s}. Its change of variables gives
#'    \deqn{p(\beta_S\mid g,S)=\frac{|G|^{1/2}}{(2\pi s^2)^{d/2}}\exp[-\beta_S^\top G\beta_S/(2s^2)].}
#'    In contribution units replace \eqn{s} by \eqn{\sigma s}.
#' 3. For the default inverse gamma law \eqn{a=1/2,b=1/16}, multiply by
#'    \eqn{b^a g^{-a-1}\exp(-b/g)/\Gamma(a)}. Substituting
#'    \eqn{t=(b+\beta_S^\top G\beta_S/(2m^2))/g} integrates out \eqn{g}:
#'    \deqn{p(\beta_S\mid S)=\frac{|G|^{1/2}\Gamma(a+d/2)}{(2\pi m^2 b)^{d/2}\Gamma(a)}\left[1+\frac{\beta_S^\top G\beta_S}{2m^2 b}\right]^{-a-d/2}.}
#'    This is multivariate Cauchy with scale factor \eqn{m\sqrt{2}/4}.
#'
#' @section What must not change:
#' Use the row divisor \eqn{n}. Invert after selecting the included columns.
#' The monitored global is \eqn{\sqrt g}. Regression applies `sigma` separately.
#' JAGS selects nonzero gated innovations in `btgram`, so an exactly zero
#' innovation drops an included index, a probability-zero event under this law.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-shared-g.R` and `tests/testthat/test-maths-factor-maps.R`.
#'
#' @param g Positive fixed value or continuous prior.
#' @param terms Terms sharing the draw.
#' @param sigma Positive unit or residual SD parameter name.
#' @return A shared prior declaration with a contribution multiplier.
#' @name prior_g
#' @noRd
NULL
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
#' More generally, an untruncated inverse gamma with shape `a` and scale `b` gives
#' a coefficient included in a model a Student t law with `2 * a` degrees of freedom
#' and scale \eqn{\sqrt{(b/a)[(G_{SS})^{-1}]_{jj}}} in units of `sigma`, where
#' \eqn{G_{SS}} is the part of \eqn{G} for the terms \eqn{S} of that model. With
#' gates on correlated terms the law averaged over them is a mixture of such laws,
#' also for a coefficient without a gate. A gate of the coefficient itself adds a
#' point mass at zero.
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
# See `prior_g()` for centering and the row divisor.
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
# See `prior_g()` for the triangular solve.
.gram_whiten <- function(z, G) t(backsolve(chol(G), t(z)))
# See `prior_g()` for the inverse map.
.gram_color <- function(x, G) x %*% t(chol(G))

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Invariance of priors on centered factor coordinates
#'
#' `.check_term_priors()` screens term declarations in `bt_expand_priors()`. It
#' uses this rule for interactions of centered with treatment or independent
#' factors. `.contrast_prior()` decides about all other terms.
#'
#' @section Model and estimand of basis invariance:
#' Exchangeability means that permuting levels preserves the law of the
#' effects \eqn{B\beta}. For a centered basis \eqn{B}, the package uses a
#' stronger sufficient condition, invariance under every orthogonal change
#' \eqn{B\mapsto BQ}.
#'
#' @section Derivation:
#' 1. In one dimension the only change is a sign. `.symmetric_law()` reflects
#'    locations and support endpoints and compares summed mixture weights by
#'    component key. Mirrored components can therefore balance.
#' 2. In higher dimensions \eqn{\|Q\beta\|^2=\|\beta\|^2} and
#'    \eqn{|\det Q|=1}. An isotropic normal, a common scale mixture, zero
#'    point mass and constant measure are invariant. Independent copies of
#'    a nondegenerate scalar law require a centered normal for full rotational
#'    symmetry (Maxwell's characterization).
#' 3. `two_levels` reduces the test to sign symmetry when all centered axes
#'    are binary. Joint centered laws share the rotation. An ordered law
#'    imposes an orientation.
#'
#' @section What must not change:
#' Independent component choices per coordinate do not give a common scale.
#' A prior that does not fit the contrasts is refused and never converted.
#' `bt_expand_priors()` and `bt_regression()` check every law that is stated for
#' a term. The conditional laws of `bt_r2_coefficients()` carry an attribute
#' that exempts them, because a variance budget has its own contrasts. In
#' `bt_regression()` a scalar law under the ID of a coefficient is not checked.
#' After predictors are joined, a term with one coefficient can have its ID as name.
#'
#' @section Decisions:
#' `2026-10-31-centered-contrasts-have-a-fixed-basis`,
#' `2027-01-01-contrasts-decide-the-prior-family`
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`.
#'
#' @param law Candidate coefficient law.
#' @param two_levels Whether all centered axes are binary.
#' @return Whether the law passes the invariance rule.
#' @noRd
.basis_invariant <- function(law, two_levels) {
  if (inherits(law, "structured_law")) return(law$distribution != "ordered")
  if (!is.null(law$contrast) && law$contrast %in% c("meandif", "orthonormal")) return(TRUE)
  if (law$distribution == "flat") return(TRUE)
  if (two_levels) return(.symmetric_law(law))
  if (law$distribution == "point") return(law$lower == 0)
  law$distribution == "normal" && law$parameters[[1L]] == 0 && law$lower == -Inf && law$upper == Inf
}

# A mixture is also symmetric when its components are mirror images.
# See `.basis_invariant()` for reflection of a mixture.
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

# Centered contrasts need a law of the whole vector, other contrasts a law of
# one coefficient. The declared contrast of a law tells them apart, because
# prior_factor() accepts only joint laws for centered contrasts.
.contrast_prior <- function(law, centered) {
  if (law$distribution == "flat" || law$distribution == "point" && law$lower == 0) return(TRUE)
  if (inherits(law, "structured_law") && is.null(law$factor_law)) return(!centered || law$distribution != "ordered")
  joint <- !is.null(law$contrast) && law$contrast %in% c("meandif", "orthonormal")
  joint == centered
}

.stop_contrast_prior <- function(term, law, axes, coding) {
  contrast <- coding[[axes[1L]]]
  label <- paste0("The ", paste(unique(coding[axes]), collapse = " and "), " contrasts of ", paste(axes, collapse = " and "))
  text <- if (contrast %in% c("meandif", "orthonormal")) {
    paste0(label, " need a multivariate prior of ", term, ". Use prior_factor() with an \"mnormal\", \"mt\" or \"mcauchy\" ",
           "distribution and contrast = \"", contrast, "\"",
           if (law$distribution == "laplace") ", or prior_regularized(\"lasso\")",
           ". For a shifted, truncated or other univariate prior, use treatment contrasts.")
  } else {
    paste0(label, " need a univariate prior of ", term, ". Use prior() or prior_factor() with contrast = \"", contrast, "\".")
  }
  .model_stop(text, c("BayesTools_contrast_prior", "BayesTools_structured_law_error"))
}

# Scalar laws are checked for the coefficients in 'assigned' only, which excludes
# the conditional laws of a variance budget.
# See `.basis_invariant()` for terms with both kinds of contrasts.
.check_term_priors <- function(design, laws, assigned = character()) {
  laws <- laws[!vapply(laws, function(law) is.null(law$contrast), logical(1)) | names(laws) %in% assigned]
  for (term in unique(design$terms[design$ids %in% names(laws)])) {
    coding <- design$term_contrast[[term]]
    centered <- names(coding)[coding %in% c("meandif", "orthonormal")]
    other <- names(coding)[coding %in% c("treatment", "independent")]
    if (!length(c(centered, other))) next
    mixed <- length(centered) && length(coding) > length(centered)
    two_levels <- all(lengths(design$levels[centered]) == 2L)
    for (law in unique(laws[intersect(design$ids[design$terms == term], names(laws))])) {
      if (!mixed) {
        if (.contrast_prior(law, length(centered) > 0L)) next
        .stop_contrast_prior(term, law, if (length(centered)) centered else other, coding)
      }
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
# See `.basis_invariant()` for term checks and `.structured_recipe()` for group ownership.
# When expanded = TRUE, keys are already resolved coefficient/parameter IDs.
#' @rdname structured-laws
#' @order 2
bt_expand_priors <- function(design, priors) .expand_priors(design, priors, stated = TRUE)

# When expanded = TRUE, keys are already resolved coefficient/parameter IDs.
# See `.structured_recipe()` for group ownership and `.basis_invariant()` for term checks.
.expand_priors <- function(design, priors, extra = character(), expanded = FALSE, context_keys = NULL, stated = FALSE) {
  .design_check(design)
  if (!is.list(priors) || !.valid_ids(names(priors))) .structured_stop("Name each prior or group once.")
  # A law of a variance budget is conditional on its amounts, not a term prior.
  conditional <- vapply(priors, function(law) isTRUE(attr(law, "conditional", exact = TRUE)), logical(1))
  priors[conditional] <- lapply(priors[conditional], structure, conditional = NULL)
  if (isTRUE(expanded)) {
    for (key in names(priors)) {
      if (!inherits(priors[[key]], "bt_law")) .structured_stop(paste("Invalid prior for", key))
    }
    .check_term_priors(design, priors)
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
      # In a joined design a term with one coefficient can have its ID as name.
      if (stated || !conditional[[key]] && !identical(ids, key)) assigned <- c(assigned, ids)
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
  .check_term_priors(design, out, assigned)
  out
}

# See `.structured_recipe()` for the units, bounds and owners on each side.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Shared sources and inclusion gates for structured terms
#'
#' `.structured_plan()` compiles the joint law used by JAGS and prior draws.
#'
#' @section Model and estimand of structured inclusion:
#' Given alternative and null weights \eqn{w_1,w_0>0}, the baseline term gate
#' \eqn{D} and the vector supplied to the predictor have law
#' \deqn{D\sim\mathrm{Bernoulli}(\pi),\quad\pi=w_1/(w_1+w_0),\qquad \beta=D\beta_1+(1-D)\beta_0.}
#' Without a null, \eqn{D=1}. Gates are independent by default. A separate
#' joint gate prior can supply their states. Shrinkage pools are independent
#' across branches. Ordered and shared g terms require zero nulls.
#'
#' @section Derivation:
#' 1. `.expand_priors()` assigns named terms before the default slope group.
#'    `.structured_side()` partitions each predictor into the units of
#'    `prior_ordered()`, `prior_regularized()` or `prior_g()`. Each distinct
#'    owner contributes its normalized source law once to the joint product.
#' 2. `mass` uses \eqn{\mathrm{logit}^{-1}(\log w_1-\log w_0)=\pi} once
#'    per term. A joint prior replaces the product of its gates' reference
#'    masses \eqn{\pi^D(1-\pi)^{1-D}} with one configuration probability.
#'    JAGS weights the reference law in proportion to joint mass divided by
#'    reference mass. `dual` selects between branches. Otherwise a closed gate gives zero.
#' 3. Offset the null owners in `right` to keep their scales independent of
#'    `left`. For shared g, the active set determines the joint Gaussian
#'    before any coefficients are generated. For ordered terms gate the total.
#' 4. `.structured_plan()` emits the corresponding draws and products.
#'    `.structured_masks()` flags fixed scales and closed or fixed totals.
#'    An open ordered increment is fixed if its bounds coincide.
#'
#' @section What must not change:
#' One term has one gate. Sharing a global scale does not tie gate states.
#' Keep location and scale owners separate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-design.R` and `tests/testthat/test-structured-laws.R`.
#'
#' @param design Location design.
#' @param priors,nulls Expanded alternative and null declarations.
#' @param group Gate identifier per coordinate.
#' @param scale,components Optional scale and component designs.
#' @return Units, shared sources, inclusion probabilities, bounds and atom flags,
#' or `NULL` if no structured term is present.
#' @noRd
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

# See `.structured_recipe()` for gates and `bt_structured_rng()` for generators.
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
# See `prior_regularized()` for conditional SDs given the recorded scales.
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
# See `.structured_recipe()` for structural monitor masks.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint prior draws of structured terms
#'
#' `.structured_simulation()` also generates draws with given gates.
#'
#' @section Model and estimand of the structured prior population:
#' A row samples the joint prior of the structured coordinates and their
#' monitors from `.structured_recipe()`. Given gates and shared sources,
#' each unit uses fresh independent innovations. The output is in fitted
#' coordinates, before formula multipliers.
#'
#' @section Derivation:
#' 1. Here gates are independent draws from `plan$inclusion`. For a compiled
#'    model, `bt_prior_draws()` supplies joint states to `.structured_simulation()`.
#'    Generate each group scale, slab variance and allocation once per row.
#' 2. For Dirichlet shares draw independent \eqn{Y_j\sim\Gamma(\alpha_j,1)}
#'    with unit rate. Put \eqn{Y_j=t p_j}, \eqn{t=\sum Y_j}. The determinant
#'    \eqn{t^{K-1}} leaves the joint density
#'    \deqn{\frac{t^{A-1}e^{-t}}{\Gamma(A)} f(p),\qquad A=\sum_j\alpha_j,}
#'    with \eqn{f} from `prior_ordered()`. Divide `raw` by row sums.
#' 3. When any shape is below one half, use the independent beta fractions
#'    derived in `.structured_bridge()`. Each logit is the log ratio of two
#'    independent unit-rate gamma draws with the beta shapes. For small
#'    \eqn{a}, generate \eqn{Y=G U^{1/a}} with \eqn{G\sim\Gamma(a+1,1)}
#'    independent of uniform \eqn{U}. Indeed, for \eqn{y>0},
#'    \deqn{f_Y(y)=\int_y^\infty \frac{a y^{a-1}}{g^a}\frac{g^a e^{-g}}{\Gamma(a+1)}\,dg=\frac{y^{a-1}e^{-y}}{\Gamma(a)}.}
#'    `draw_log_gamma` takes logs before the power. `rem` carries the unused
#'    fraction. Both generators give the same allocation law.
#' 4. Multiply totals by `.ordered_shares()`, normals by `.structured_sd()`
#'    or transform the active normals as in `prior_g()`. Select the gated
#'    branch, retaining `events` and source-based `atom` flags.
#'
#' @section What must not change:
#' Keep shared draws aligned across units, including allocations of closed terms.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R` and `tests/testthat/test-shared-g.R`.
#'
#' @param design Fitted predictor basis.
#' @param priors,nulls Alternative and optional null laws.
#' @param n Number of rows.
#' @return A joint draw population with gate and atom masks.
#' @name bt_structured_rng
#' @noRd
NULL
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
# See `bt_structured_rng()` for the joint generator and supplied gate states.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior coordinates and factor cells of a structured term
#'
#' Extracts aligned rows for one location or scale term.
#'
#' @section Model and estimand of structured term draws:
#' For each posterior row, optionally conditional on the term gate \eqn{D=1},
#' return its coefficients, cell effects, gated totals, allocations or
#' alternative conditional SDs. Cells use unshifted contrasts per numeric
#' coordinate. To obtain the predictor contribution, apply the formula
#' multipliers and subtract the column shifts times the effective coefficients.
#'
#' @section Derivation:
#' 1. For factor levels \eqn{\ell}, multi-column indices \eqn{q} and design
#'    positions \eqn{r_{ja}}, form the contrast and project the fitted vector:
#'    \deqn{W_{(\ell,q),j}=\prod_{a\in F} C_a[\ell_a,r_{ja}]\prod_{a\in M}1[q_a=r_{ja}],\qquad f=W\beta.}
#'    `axes` lists factors \eqn{F} and `wide` lists numeric axes \eqn{M}.
#'    `bt_project()` evaluates the contrast. Splitting a joined term label can
#'    miss a prefixed factor and return increments instead of level effects.
#' 2. Read the stored totals and random shares, repeating fixed shares for each row.
#'    For ridge, lasso or horseshoe alternatives, `.structured_sd()` gives
#'    \eqn{s} from the scale monitors. Report \eqn{s} on inclusion and \eqn{Ds}
#'    unconditionally. With only a regularized null, no alternative SD exists
#'    and extraction fails while naming an empty matrix.
#'
#' @section What must not change:
#' Condition on inclusion through the event. A closed gate leaves fractions
#' defined even though its ordered coefficients vanish.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-design-transforms.R` and `tests/testthat/test-joint-design.R`.
#'
#' @param fit Fitted model.
#' @param term Fitted term key.
#' @param quantity Coordinates, levels, total, allocation or SD.
#' @param conditional Restrict to the open gate.
#' @return A matrix in retained row order.
#' @name bt_structured_draws
#' @noRd
NULL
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
    # The label of a distributional formula has one prefix, its variables have one each.
    axes <- names(design$levels)[colSums(design$columns[ids, names(design$levels), drop = FALSE] != 0) > 0]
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Point masses of ordered projections
#'
#' `bt_project()` calls this after selecting rows and folding aliases.
#'
#' @section Model and estimand of ordered projection atoms:
#' For contrast \eqn{w^\top\beta} the target is its value and membership
#' in a point mass, conditional on the retained row's discrete state. A
#' contribution constant in every remaining continuous source is atomic.
#'
#' @section Derivation:
#' 1. `bt_ordered_contrast()` reduces each unit. Move a constant share
#'    coefficient from the increments in `multiplier` to the stored total.
#' 2. For point totals with one remaining shared simplex \eqn{p}, collect
#'    reduced weights \eqn{w_u} and gated totals \eqn{t_u} by `split`:
#'    \deqn{\sum_u t_u w_u^\top p=c^\top p,\qquad c=\sum_u t_u w_u.}
#'    This is constant precisely when all vertex values \eqn{c_j} agree.
#'    Use that common value or evaluate the share sum and clear the atom flag.
#' 3. For the other active coordinates use the linear product and require
#'    all their masks for an atom. `.exact_dot_matrix()` evaluates atomic rows.
#'    This can miss atoms when products of several shared allocations cancel.
#'
#' @section What must not change:
#' A complete set of increments contributes its stored total. A sampled zero
#' cannot establish that a contrast is fixed.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`.
#'
#' @param fit Fitted model.
#' @param weights Contrast rows.
#' @param keep Selected draw mask.
#' @param values,atoms Initial projections and atom flags.
#' @return Updated values and point-mass membership.
#' @noRd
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
# See `prior_ordered()` for the product of indexed fractions.
.ordered_shares <- function(unit, draws) {
  Reduce(`*`, lapply(unit$factors, function(own) {
    if (is.null(own$shares)) return(matrix(own$fixed[own$at], nrow(draws), length(own$at), byrow = TRUE))
    draws[, own$shares[own$at], drop = FALSE]
  }))
}

# A unit whose increments are those of one ordered factor
# See `bt_ordered_contrast()` for the one-axis representation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reduction of a contrast over ordered increments
#'
#' `.structured_projection()` and `.structured_limits()` use these reduced weights.
#'
#' @section Model and estimand of the allocation contrast:
#' With gated total \eqn{t} and ordered shares \eqn{p_a} from `prior_ordered()`,
#' express the weighted increment sum using only allocations on which it depends:
#' \deqn{w^\top\beta=t\sum_{j_1,\ldots,j_A} w_{j_1,\ldots,j_A}\prod_a p_{a,j_a}.}
#'
#' @section Derivation:
#' 1. Fill missing weights with zero. Move axis \eqn{k} to the rows of `rows`,
#'    whose columns index all remaining combinations.
#' 2. Each new column weight is \eqn{\sum_i p_{k,i}w_{i,j}}. If the entries
#'    coincide, their common value follows from \eqn{\sum_i p_{k,i}=1}.
#'    For a fixed allocation evaluate the dot product. Otherwise keep this axis.
#' 3. Repeat after each contraction because a different axis can become constant.
#'    A scalar result multiplies the total directly.
#'
#' @section What must not change:
#' Keep the first axis fastest. Never divide by the total to recover shares.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`.
#'
#' @param unit Bound ordered unit.
#' @param weights Named increment weights.
#' @return Reduced weights, array dimensions and remaining factors.
#' @name bt_ordered_contrast
#' @noRd
NULL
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Support endpoints for ordered terms
#'
#' Computes the ordered part of each gate configuration for `bt_continuous_support()`.
#'
#' @section Model and estimand of ordered support bounds:
#' Fix the gate vector. For open units with signed totals in intervals
#' \eqn{[L_u,U_u]} and reduced allocation contrasts \eqn{h_u(p)} from
#' `bt_ordered_contrast()`, find the infimum and supremum of
#' \eqn{\sum_u T_u h_u(p)} over their joint support.
#'
#' @section Derivation:
#' 1. At fixed finite totals the sum is affine in each distinct simplex with
#'    all others fixed. It is a convex combination of the values at that
#'    simplex's vertices. Repeat for every simplex to obtain joint vertices.
#' 2. At vertex \eqn{v}, `w` is the corresponding weight of a unit. Its
#'    lower endpoint is \eqn{\min(w L_u,w U_u)}, its upper the maximum.
#'    Zero gives zero even at an infinite bound. Add over open units, then
#'    minimize `lo` and maximize `hi` across vertices, taking limits for
#'    unbounded totals.
#' 3. `group` joins units linked by shared allocations. Disjoint groups vary
#'    independently, so their respective endpoints add.
#'
#' @section What must not change:
#' Use one common vertex per shared allocation. Separate optimization of
#' dependent terms can widen the interval.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-structured-laws.R`.
#'
#' @param model Bound model.
#' @param parts Contrast weights and open gates per configuration.
#' @return Lower and upper bounds by configuration and the covered IDs.
#' @noRd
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
      lo[on, ] <- sweep(lo[on, , drop = FALSE], 2L, extrema[1L, ], bt_add_constants)
      hi[on, ] <- sweep(hi[on, , drop = FALSE], 2L, extrema[2L, ], bt_add_constants)
    }
    lower <- bt_add_constants(lower, apply(lo, 1L, min))
    upper <- bt_add_constants(upper, apply(hi, 1L, max))
  }
  list(lower = lower, upper = upper, ids = as.character(ids))
}
