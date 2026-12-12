# ============================================================================ #
# hypothesis-BF.R
# ============================================================================ #
#
# Generic Bayes factors for scalar prior/posterior quantities.
#
# ============================================================================ #


#' @title Hypothesis Bayes Factors
#'
#' @description Computes Bayes factors for scalar hypotheses written as
#' expressions, for example \code{"theta = 0"}, \code{"theta > 0"}, or
#' \code{"theta = 0 vs theta > 0"}. \code{hypothesis_BF()} is a generic: the
#' default method evaluates posterior draws and marginal posteriors, and the
#' method for a fitted model (\code{BayesTools_fit}) tests the quantities of
#' its parameter catalog by their public names (see Fitted models). Factor/posterior-list levels can be
#' referenced as \code{"mu_alloc[alternate] > mu_alloc[random]"} when the
#' marginal posterior carries joint prior information. Level names that
#' contain brackets, such as the \code{cut()} level \code{(0,1]}, are
#' referenced by quoting the whole reference in backticks,
#' \code{"`mu[(0,1]]` > `mu[(1,2]]`"}, or with the parameter catalog's escaped
#' level form \code{mu["(0,1\%5D"]}. Point-null hypotheses use
#' \code{\link{Savage_Dickey_BF}} when a \code{marginal_posterior} object is
#' supplied, including precomputed qCMDE/IWMDE posterior ordinates when
#' \code{density_method = "precomputed"}. Level-specific
#' \code{marginal_posterior.*} subclass vectors with attached density
#' metadata are accepted as marginal posterior inputs; parent-level
#' \code{posterior_density}, \code{posterior_densities},
#' \code{posterior_ordinate}, or \code{posterior_ordinates} metadata on a
#' marginal-posterior list is reused for matching level hypotheses.
#'
#' @param posterior posterior draws, a \code{marginal_posterior}, a
#' \code{marginal_inference} object, or a data frame/matrix of posterior draws,
#' or a model fitted with [JAGS_fit()] (a \code{BayesTools_fit}).
#' Posterior draws must be finite and quantity names must be unique.
#' @param prior prior draws for numeric/data-frame inputs, or for numeric
#' draws a scalar BayesTools prior object (including mixture and
#' spike-and-slab priors). Quantity names in draw tables must be unique.
#' Ignored when \code{posterior} already contains deterministic prior density
#' information.
#' @param hypothesis character vector with scalar hypothesis statements written
#' in the restricted grammar described in Details, or, for posterior draws and
#' marginal posteriors, a validated object from [hypothesis_parse()]. The method
#' for a fitted model takes character strings only and stops with the
#' \code{BayesTools_hypothesis_statement} condition for a parsed hypothesis.
#' @param parameter optional scalar quantity name for numeric vectors or
#' \code{marginal_posterior} objects.
#' @param logBF whether to display the Bayes factor on the log scale.
#' @param BF01 whether to display the inverse Bayes factor.
#' @param seed optional finite seed used by downstream helpers that sample.
#' The caller's random-number generator state is restored after the call.
#' @param density_method posterior density source for point-null tests.
#' \code{"KDE"} uses kernel density estimates. \code{"normal"} uses a normal
#' approximation to the posterior density at the null. \code{"precomputed"}
#' requires valid \code{posterior_ordinate} or \code{posterior_density}
#' metadata ([posterior_metadata()]) and errors if no valid precomputed
#' source is available. KDE
#' point-null tests use boundary reflection when exact support metadata is
#' attached to the marginal posterior or to matched \code{posterior_density}
#' metadata, and, for numeric draws with a prior object, at the bounds that
#' prior object declares (its truncation, or the support of its family) when
#' the draws lie within them; other numeric and data-frame expression tests
#' use standard Gaussian sample KDE. For numeric draws with a prior object that
#' declares point masses, the posterior ordinate is that of the absolutely continuous part:
#' the share of the draws not at a declared point-mass location times the KDE
#' of those draws. A point hypothesis on a linear expression of marginal-posterior
#' parameters or levels (sums, differences, and constant multiples, e.g.,
#' \code{mu[B] - mu[A] = 0}; functions and powers only of constants) is tested
#' as a Savage-Dickey ratio of that linear combination: the prior density and
#' exact support come from the joint prior context and the posterior ordinate
#' is the normal approximation (\code{"normal"}) or the KDE with boundary
#' reflection at bounded supports (per mixture component, see
#' [Savage_Dickey_BF]). An affine expression of a numeric quantity with a
#' prior object uses the exact density of that transformed prior. Only
#' user-supplied prior draws use the sample KDE of the prior expression draws,
#' with a classed warning (see Value).
#' Finite sample and KDE evaluation ranges are not treated as exact support,
#' so finite point hypotheses outside those ranges use kernel-tail density
#' estimates.
#' @param include_densities whether to add \code{prior_density} and \code{posterior_density}
#' when the request contains a point hypothesis. These report the prior and
#' posterior density at the tested point on its requested scale. For a
#' nested zero null under a sampled multiplier the Bayes factor uses the
#' declared coefficient. Requesting applied densities for this test is
#' unavailable because the applied and declared ordinates can differ.
#' @param include_probabilities whether to add \code{prior_prob_alt}, \code{posterior_prob_alt},
#' \code{prior_prob_null}, and \code{posterior_prob_null} when the request
#' contains a region or an explicit \code{unconstrained} side. Each probability
#' is the mass of the labelled side under the encompassing prior or posterior
#' on the selected scale and conditioning event. An unconstrained side has
#' mass one. Inapplicable cells in a mixed table are \code{NA}.
#' @param include_method whether to add the \code{method} used for each Bayes factor.
#' Point tests identify the posterior density estimator, for example
#' \code{"Savage-Dickey (KDE)"}. A precomputed density reports the estimator
#' recorded by the provider when available. Comparing two regions reports
#' \code{"prior-posterior odds"}. Comparing a region with \code{unconstrained}
#' in either direction reports \code{"encompassing prior"}.
#' All three display options default to \code{FALSE}. The default table contains
#' \code{Alternative}, \code{Null}, \code{BF}, and \code{BF_error}
#' (printed as \code{error\%(BF)}). \code{BF01} inverts the displayed Bayes
#' factor and preserves the hypothesis labels, densities, and probabilities.
#' @param include_pairwise whether to add the pairwise Bayes factors of the
#' statements with more than two hypotheses (see More than two hypotheses), as
#' a second table. It has no effect on a request without such a statement.
#' @param namespace,component,transform_scaled,apply_modifiers,conditional,density_control,n_samples
#' arguments of the method for a fitted model, passed to
#' [hypothesis_BF_model()], which documents them: the component of the model
#' that the statements refer to (\code{namespace}: the formula parameter such
#' as \code{"mu"}, \code{"model"}, or \code{"random"}), the level of a factor
#' term that references to the term without a level stand for
#' (\code{component}, which combines with \code{namespace}), the scale
#' (\code{transform_scaled = FALSE}, the default, tests the fitted scale as in
#' [JAGS_estimates_table()]), the conditioning of the tested quantities on
#' their inclusion events, the settings of the density backend, and the number
#' of prior samples.
#' @param ... for the \code{cbind()} method, the tables to bind; unused by the
#' \code{as.data.frame()} method. The method for draws takes no further
#' arguments and stops on unknown ones; the method for a fitted model warns
#' about them.
#'
#' @details Level combinations require the same complete declared joint prior
#' context. Fixed reference levels use the shared typed ordinate refusals;
#' whole-factor requests retain results for eligible sibling levels.
#' Region Bayes factors are calculated from their canonical log ratios even
#' when intermediate diagnostic odds are outside the natural-scale range.
#' A transitive ratio with both a numerically zero posterior point ordinate and
#' zero posterior region mass is undefined and returns \code{NA} with a warning
#' recorded in the result.
#'
#' The hypothesis language accepts arithmetic expressions, logical regions,
#' and chained inequalities for intervals:
#'
#' \preformatted{
#' hypothesis := statement [ "vs" statement ]
#'             | comparand "vs" "unconstrained"
#'             | "unconstrained" "vs" comparand
#' statement  := point | region
#' comparand  := arithmetic ( "=" | "==" ) finite_number | region
#' point      := arithmetic ( "=" | "==" | "!=" ) finite_number
#' region     := relation | interval
#'             | "(" region ")"
#'             | "!" region
#'             | region ( "&" | "|" ) region
#' relation   := arithmetic ( "<" | "<=" | ">" | ">=" ) arithmetic
#' interval   := lower ( "<" | "<=" ) arithmetic ( "<" | "<=" ) upper
#'             | upper ( ">" | ">=" ) arithmetic ( ">" | ">=" ) lower
#' }
#'
#' Arithmetic expressions may contain parameter identifiers, finite numeric
#' literals, parentheses, \code{+}, \code{-}, \code{*}, \code{/}, \code{^},
#' and the one-argument functions \code{abs()}, \code{exp()}, \code{log()},
#' \code{sqrt()}, \code{plogis()}, and \code{qlogis()}. Every constant
#' arithmetic subexpression must evaluate to one finite number. A point value
#' may be one finite numeric literal, optionally preceded by one unary sign, or
#' another parameter expression. Symbolic right-hand sides are normalized to a
#' difference from zero. Relations with a constant on the left and a parameter
#' expression on the right are normalized to the equivalent parameter-left
#' form.
#'
#' An interval has two finite constant bounds with the lower below the upper.
#' For example, \code{"-0.1 <= mu <= 0.1"} compares practical equivalence
#' with its complement, using posterior odds of the interval divided by its
#' prior odds. A BF10 above one favors the interval. A strict inequality
#' excludes a point mass at that endpoint. An explicit comparison such as
#' \code{"-0.1 <= mu <= 0.1 vs mu > 0.1"} compares the interval with the
#' upper tail alone. Use \code{"-0.1 <= mu <= 0.1 vs unconstrained"}
#' to compare the interval with the full model. This BF is the posterior
#' probability of the interval divided by its prior probability. Reversing
#' the two sides gives the reciprocal. The full model retains the fitted
#' prior, parameter support, and conditioning selected for the test.
#'
#' Equality defines a point hypothesis and may appear only as the top-level
#' relation of a statement. It cannot be parenthesized inside, negated, or
#' combined as a region. Region relations may be parenthesized, negated, and
#' combined with the element-wise operators \code{&} and \code{|};
#' \code{&&} and \code{||} are not supported. Backticks permit
#' non-syntactic parameter names. In particular, escaped identifiers such as
#' \code{`Inf`} refer to parameters, while unescaped \code{Inf}, \code{NaN},
#' \code{NA}, \code{TRUE}, and \code{FALSE} are reserved literals and are
#' rejected. Whitespace-delimited \code{vs} (in any case) outside backticks is
#' the separator word of a hypothesis, so a parameter named \code{vs} is written
#' with backticks (\code{`vs`}), as \code{hypothesis_render()} writes it.
#'
#' \tabular{lll}{
#' \strong{Form} \tab \strong{Status} \tab \strong{Reason} \cr
#' \code{theta = -0.5} \tab accepted \tab point with a finite literal \cr
#' \code{theta = phi} \tab accepted \tab normalized to \code{theta - phi = 0} \cr
#' \code{0 > theta} \tab accepted \tab normalized to \code{theta < 0} \cr
#' \code{(theta > 0)} \tab accepted \tab parenthesized region \cr
#' \code{!(theta > 0)} \tab accepted \tab negated region \cr
#' \code{theta > 0 & abs(phi) < 2} \tab accepted \tab combined regions \cr
#' \code{`Inf` > 0} \tab accepted \tab escaped parameter identifier \cr
#' \code{!(theta == 0)} \tab rejected \tab point equalities cannot be negated \cr
#' \code{theta = 1 + 1} \tab rejected \tab constant point value is not one literal \cr
#' \code{theta > 0 && phi < 1} \tab rejected \tab scalar boolean operator \cr
#' \code{sin(theta) > 0} \tab rejected \tab function outside the whitelist
#' }
#'
#' Prior region masses of deterministic prior densities use the structure that
#' [prior_density_ordinate()] classifies, for regions whose relations are
#' linear in the quantity (e.g., \code{theta > 0}, \code{2 * theta < 1}, and
#' their combinations with \code{&}, \code{|}, and \code{!}): point masses
#' contribute their exact probability, scalar and normal-sum priors their
#' exact distribution functions, and Gaussian convolutions and
#' conditional-normal scale mixtures the conditional-normal quadrature of the
#' ordinate over the other term, split at the same breakpoints, with the
#' Gaussian peak (where the ordinate uses one) at every finite region bound;
#' mixture, model, and design-row components are summed with their
#' probabilities. A quadrature that fails its diagnostics, or evaluates to
#' exactly zero, stops with an error. Other prior densities and regions use the
#' prior-density grid, which resolves the region boundaries on that grid: a
#' boundary is located by bisection within each grid cell where the condition
#' changes, but region features narrower than the grid spacing may be missed.
#'
#' Affine expressions retain an unshifted linear numerator and a checked
#' constant divisor. Point inference evaluates that numerator at the translated
#' null; diagnostic density heights retain the requested quantity units. Numerical
#' coefficient, boundary or log-ordinate resolution loss raises
#' \code{BayesTools_hypothesis_numerical_unavailable} (ordinate parent) or
#' \code{BayesTools_hypothesis_region_numerical_unavailable} (region parent), also
#' \code{BayesTools_numerical_unavailable} and \code{BayesTools_numerical_condition}.
#' The log-resolution screen is a conservative floating-point heuristic, not an
#' estimator or backend error bound. Finite log values may correspond to displayed
#' natural-scale zero or infinity. \code{raw_log_BF} and
#' \code{numerical_diagnostics} retain aligned diagnostics; BF formatting uses the
#' live column carrier, which replacement, arithmetic and Math operations invalidate.
#' Supported scalar affine and Boolean regions use deterministic prior laws
#' even when prior draws are available, as do regions over explicit factor
#' levels whose comparisons are all of one linear combination of the levels
#' (e.g., \code{mu_fac[A] > mu_fac[B] + 0.5}), which use the exact structural
#' mass of that combination. Unsupported regions (nonlinear expressions or
#' comparisons of different combinations, e.g., \code{mu_fac[A] > 0 &
#' mu_fac[B] > 0}) retain their sampled route, or their existing no-draw grid
#' route. Only the sampled route draws from the joint prior. For coefficient
#' targets, it draws only the priors that the levels' coefficients depend on:
#' by default a coefficient whose prior has \code{multiply_by} is tested in the units of
#' its prior, so its hypotheses do not draw the multiplier (e.g., a residual SD
#' whose prior cannot be sampled) unless the original-scale transform
#' (\code{transform_scaled = TRUE}) combines the target with a coefficient
#' that has the multiplier (e.g., the intercept with a standardized slope).
#' With \code{apply_modifiers = TRUE}, a nonzero threshold uses the applied
#' law of the coefficient. For a point on a stochastic product, request
#' \code{density_method = "KDE"} explicitly. No conditional ordinate is
#' available for this target and a kernel estimate can be less accurate.
#' A point at zero with a common nonzero multiplier still tests the nested
#' model on the declared coefficient, and a common positive multiplier
#' also preserves signs and homogeneous level comparisons.
#' Use the fit for a nested zero point or a variance point on a stochastic
#' product. The extracted marginal alone does not supply the declared
#' coefficient or the paired SD. Other point tests on the extracted
#' product require explicitly requesting \code{density_method = "KDE"}.
#' Linear-predictor targets, a coefficient without a prior of its own, and
#' legacy standardization information without a declared coefficient
#' transform draw the whole prior list. With standardization information, so
#' does a prior list in which a prior outside the target's dependencies is an
#' R-squared budget, a regularized, ordered, vector or mixture prior: the
#' draws warn about unused standardization entries as the whole list's draws
#' do, and the columns of those priors are known only from their draws.
#' Deterministic prior numerical
#' diagnostics (method, absolute error and convergence when available) can be
#' inspected with \code{attr(result, "prior_numerical_diagnostics")}; they are
#' row-aligned through subsetting. \code{BF_error} remains Monte Carlo-only and
#' omits prior Monte Carlo variance only for the actual deterministic route.
#' Accepted positive scalar prior-region probabilities retain their backend
#' log probabilities for canonical BF ratios, including positive subnormal
#' masses. Natural zero or non-finite prior masses remain unavailable.
#'
#' @section More than two hypotheses:
#' A statement with several \code{vs}, such as
#' \code{"mu < 0 vs mu = 0 vs mu > 0"} or
#' \code{"mu < -0.1 vs -0.1 <= mu <= 0.1 vs mu > 0.1"}, compares three or more
#' hypotheses. Each is a point (\code{=}) or a region of the same quantity,
#' written in the same way and built from comparisons with numbers, and the
#' hypotheses must exclude each other: regions that share an interval stop with
#' an error of class \code{BayesTools_hypothesis_statement}, as do
#' \code{unconstrained} and \code{!=} hypotheses, which contain the others. The
#' table has one row per hypothesis. Its Bayes factor compares the hypothesis
#' with the others (\code{Null} is \code{"others"}) under equal weights: every
#' hypothesis has the Bayes factor against the unconstrained distribution that
#' \code{"mu < 0 vs unconstrained"} reports, and the row divides it by the mean
#' of those of the other hypotheses. With two hypotheses this is their ordinary
#' Bayes factor. The value changes with the way the other hypotheses divide the
#' rest of the parameter space. \code{include_densities} and
#' \code{include_probabilities} add the prior and posterior density or
#' probability of the hypothesis of the row; a row has no null side to
#' describe. \code{include_pairwise = TRUE} adds a second table (attribute
#' \code{"pairwise"}, printed below the first) with one row per pair of
#' hypotheses, in the order written, and the columns of the two-sided
#' statement of the pair. \code{as.data.frame()} returns both tables in one
#' frame, the pairs with the component \code{"hypothesis/pairwise"}. Rows of a
#' statement with more than two hypotheses are named by the statement and the
#' hypothesis or pair, for example \code{"mu (2.1)"} and \code{"mu (2.1-3)"}.
#' The statements are character strings: [hypothesis_parse()] reads such a
#' statement as its two-sided statements, which the method for posterior
#' draws evaluates as separate rows and the method for a fitted model does
#' not accept.
#'
#' @return A BayesTools table of class \code{BayesTools_hypothesis_BF}. The
#' \code{BF_error} column reports approximate relative Monte Carlo error
#' percentage when available. Region odds errors are computed on
#' \code{log(BF)} from prior/posterior region indicators using an iid
#' delta-method approximation on the flattened draws; they do not adjust for
#' MCMC autocorrelation. Prior region masses computed deterministically from a prior
#' object's distribution function contribute no Monte Carlo error.
#' Point-vs-region errors combine the available
#' point-density and region-mass errors on the \code{log(BF)} scale.
#' Point-null tests require a regular prior ordinate with finite log density at
#' the null value that [prior_density_ordinate()] classifies exactly from the
#' prior's structure, on every route. Otherwise they stop with a classed error
#' condition, which callers should match by class rather than by message:
#' \code{BayesTools_point_mass_at_null} (a prior point mass at the null),
#' \code{BayesTools_infinite_ordinate}, \code{BayesTools_zero_ordinate},
#' \code{BayesTools_undefined_ordinate}, or \code{BayesTools_inexact_ordinate}
#' (no exact structural ordinate, e.g., a nonlinear expression of a
#' deterministic prior, a prior-density combination evaluated only on a
#' numerical grid, a structural quadrature rejected by its diagnostics,
#' or a density grid without recorded provenance). Each of
#' these conditions also has class \code{BayesTools_hypothesis_ordinate}.
#' For a whole-factor statement expanded into several quantities, known
#' ordinate errors produce an \code{NA} row with method \code{"unavailable"}
#' and the original reason; valid siblings are computed. Declared formula
#' measure refusals of class \code{BayesTools_formula_measure_unavailable}
#' behave likewise, preserving their original reason and diagnostics. Only
#' the declared formula-measure cause allow-list is localized; metadata,
#' refit, and programming errors propagate. Direct scalar and
#' explicitly indexed tests remain strict. Known numerical prior-region errors
#' behave likewise, with classes \code{BayesTools_prior_region_mass_unavailable},
#' \code{BayesTools_prior_region_route_unavailable},
#' \code{BayesTools_prior_region_grid_unavailable}, or
#' \code{BayesTools_prior_region_probability_rejected}, all also
#' \code{BayesTools_hypothesis_region}. Missing deterministic provenance for a
#' region remains a metadata error, including in whole-factor tables.
#' The specific \code{BayesTools_transformation_image_unavailable} leaf also
#' produces an unavailable whole-factor row with its reason; other
#' transformation and input errors remain strict. Scalar tests retain the
#' original refusal.
#' User-supplied prior draws (numeric or data-frame inputs without a prior
#' object) have no structural prior density: their prior ordinate is the
#' kernel (or normal) estimate of the prior expression draws, returned with a
#' warning of classes \code{BayesTools_inexact_ordinate} and
#' \code{BayesTools_hypothesis_ordinate}.
#' Region tests require positive prior mass for every compared region. An
#' implicit region statement is compared with its complement, which therefore
#' also needs positive prior mass. Independently evaluated complements remain
#' valid even when the other natural probability rounds to one. Explicit
#' comparisons such as
#' \code{"theta > 0.5 vs theta > 0"} accept an encompassing region with prior
#' mass one. Rows are labelled by quantity; when several statements refer to
#' the same quantity, the statement number is appended, e.g.
#' \code{theta (2)}. A call cannot combine statements that reference explicit
#' levels of a factor (\code{mu_fac[A] > 0}) with statements that reference
#' the whole factor (\code{mu_fac = 0}); it stops with an error naming the
#' restriction, and the two kinds are evaluated in separate calls.
#' A symbolic comparison on both sides uses its centered scalar expression:
#' \code{"theta = phi vs theta > phi"} and
#' \code{"theta - phi = 0 vs theta - phi > 0"} are supported. Reversed spelling
#' \code{"theta = phi vs phi < theta"} remains conservatively unavailable;
#' use the supported orientation or centered spelling.
#' A reference to a quantity or level that \code{posterior} does not contain,
#' and a \code{parameter} that it does not contain, stop with an error of
#' class \code{BayesTools_parameter_not_found} (also
#' \code{BayesTools_parameter_resolution_error}), as unresolved selectors of
#' [parameter_catalog_resolve()] do; its fields \code{alias} and
#' \code{available} name the unresolved and the available references.
#'
#' @section Fitted models:
#' \code{hypothesis_BF(fit, "(mu) cor = 0.9", BF01 = TRUE, seed = 1)} tests the
#' quantities of the parameter catalog ([parameter_catalog()]) of a fitted
#' model by the names that [JAGS_estimates_table()] shows, without backticks
#' (coefficients such as \code{"x"} or \code{"x_fac[B]"}, random-effect
#' quantities such as \code{"(mu) sd(intercept)"} or \code{"(mu) cor"},
#' scalar parameters such as \code{"sigma"}, and the total and the allocation
#' shares of an ordered term, \code{"f{total}"} and \code{"f[share: mid]"},
#' also by their earlier names \code{"f_ordered_total"} and
#' \code{"f_ordered_allocation[mid]"}), and statements with \code{vs}
#' work as for draws. The total of a point prior is fixed by the model. On the
#' original scale (\code{transform_scaled = TRUE}) a total is tested when the
#' scaling leaves the coefficients of its term unchanged; the shares are
#' unitless. By default (\code{conditional = TRUE}) a quantity whose prior has
#' a null component (a spike-and-slab coefficient, the total of a
#' spike-and-slab or mixture prior) is tested within its inclusion event: the
#' hypotheses restrict the prior and posterior of the included quantity, and a
#' line under the table names the event and its posterior probability. A
#' quantity without a null component is always included, and
#' \code{conditional} does not change its test. \code{conditional = FALSE}
#' describes the model-averaged prior and posterior as fitted; there a point
#' null at a prior point mass (a spike-and-slab coefficient at its spike)
#' stops with \code{BayesTools_point_mass_at_null}.
#' The fit method evaluates the Savage-Dickey density ratio
#' \insertCite{dickey1971weighted,wagenmakers2010bayesian}{BayesTools} at the
#' posterior and prior ordinates of the tested quantity;
#' [hypothesis_BF_model()] describes the engine, its refusals, and the density
#' backends that evaluate point hypotheses ([hypothesis_density_backend()]).
#' When the marginal carries all the information for the test, the
#' result is the same as extracting the quantity
#' ([parameter_mixed_posterior()] or [as_mixed_posteriors()] with
#' [marginal_posterior()]) and testing its draws. For a stochastic
#' multiplier, use the fit for nested zero and variance point tests.
#'
#' A statement whose quantity depends on a parameter with an improper prior
#' ([prior_jeffreys()]) is undefined and stops with an error of class
#' \code{BayesTools_hypothesis_improper_prior} (parent
#' \code{BayesTools_improper_prior}; fields \code{statement},
#' \code{statement_index} and \code{parameters}). The refusal names every
#' submitted statement that depends on an improper prior, as submitted and in
#' the order submitted (\code{statement_index} gives their positions; a
#' statement with more than two hypotheses is named as a whole). The
#' dependence is that of the quantity's prior law:
#' the parameter itself, an original-scale intercept that involves it, a
#' marginal mean or contribution that includes the intercept, and a
#' coefficient whose \code{multiply_by} multiplier is the parameter when it is
#' tested in the units of the multiplier (a contribution). Coefficients are
#' otherwise tested in the units of their priors, so with an improper residual
#' SD \code{"x = 0"}, \code{"x > 0"}, \code{"f[b] = f[c]"} and
#' \code{"f[b] > f[c]"} remain available; their prior draws never come from an
#' improper prior.
#'
#' @references
#' \insertAllCited{}
#'
#' @export
hypothesis_BF <- function(posterior, ...){

  UseMethod("hypothesis_BF")
}


#' @rdname hypothesis_BF
#' @exportS3Method hypothesis_BF default
hypothesis_BF.default <- function(posterior, prior = NULL, hypothesis,
                                  parameter = NULL, logBF = FALSE,
                                  BF01 = FALSE, seed = NULL,
                                  density_method = c("KDE", "normal", "precomputed"),
                                  include_densities = FALSE, include_probabilities = FALSE,
                                  include_method = FALSE, include_pairwise = FALSE, ...) {

  if(...length() > 0L){
    unused <- names(list(...))
    if(is.null(unused)){
      unused <- rep("", ...length())
    }
    stop(
      "unused argument", if(length(unused) > 1L) "s", " (",
      paste0(ifelse(nzchar(unused), paste0(unused, " = "), ""),
             vapply(list(...), function(x) paste(deparse(x), collapse = ""),
                    character(1)), collapse = ", "),
      ")",
      call. = FALSE
    )
  }
  check_bool(include_pairwise, "include_pairwise", allow_NA = FALSE)
  # a statement with more than two hypotheses is evaluated as two-sided
  # statements and assembled (hypothesis-multiway.R)
  multiway <- .hypothesis_multiway_expand(hypothesis, include_pairwise)
  if(!is.null(multiway)){
    check_bool(include_densities, "include_densities", allow_NA = FALSE)
    check_bool(include_probabilities, "include_probabilities", allow_NA = FALSE)
    check_bool(include_method, "include_method", allow_NA = FALSE)
    check_bool(logBF, "logBF", allow_NA = FALSE)
    check_bool(BF01, "BF01", allow_NA = FALSE)
    ast <- hypothesis_parse(multiway[["statements"]])
    .hypothesis_multiway_check(ast, multiway)
    full <- .hypothesis_multiway_catch(hypothesis_BF.default(
      posterior = posterior, prior = prior, hypothesis = multiway[["statements"]],
      parameter = parameter, seed = seed, density_method = density_method,
      include_densities = TRUE, include_probabilities = TRUE, include_method = TRUE
    ), multiway)
    return(.hypothesis_multiway_assemble(
      full, multiway, ast, include_densities, include_probabilities, include_method,
      logBF, BF01
    ))
  }
  hypothesis_ast <- if(inherits(hypothesis, "BayesTools_hypothesis_ast")){
    .bt_validate_hypothesis_ast(hypothesis)
    hypothesis
  }else{
    hypothesis_parse(hypothesis)
  }
  columns <- .hypothesis_BF_output_columns(
    hypothesis_ast, include_densities, include_probabilities, include_method
  )
  .hypothesis_applied_extracted_check(posterior, hypothesis_ast, density_method)
  draws <- function() .hypothesis_BF_draws(
    posterior = posterior, prior = prior, hypothesis = hypothesis_ast,
    parameter = parameter, logBF = logBF, BF01 = BF01, seed = seed,
    density_method = density_method, columns = columns
  )
  if(!is.character(hypothesis)){
    return(draws())
  }
  # a refusal names the statements as submitted
  .hypothesis_improper_restate(draws(), submitted = hypothesis)
}


# The fit engine supplies the same selected columns for every parameter group.
.hypothesis_BF_draws <- function(posterior, prior = NULL, hypothesis, parameter = NULL,
                                 logBF, BF01, seed, density_method, columns, region_posterior = NULL) {

  check_char(parameter, "parameter", check_length = 1, allow_NULL = TRUE,
             allow_NA = FALSE)
  check_bool(logBF, "logBF", allow_NA = FALSE)
  check_bool(BF01, "BF01", allow_NA = FALSE)
  check_real(seed, "seed", check_length = 1, allow_NULL = TRUE,
             allow_NA = FALSE)
  if(!is.null(seed) && !is.finite(seed)){
    stop("'seed' must be finite.", call. = FALSE)
  }
  density_method <- .hypothesis_density_method(density_method)
  .hypothesis_validate_input_integrity(posterior, prior)

  seed_state <- .bt_formula_prediction_seed(seed)
  on.exit(.bt_formula_prediction_restore_seed(seed_state), add = TRUE)

  statements <- hypothesis$statements
  sources    <- vapply(statements, `[[`, character(1), "source")
  quantities <- .bt_hypothesis_improper_catch(.as_hypothesis_quantities(
    posterior  = posterior,
    prior      = prior,
    statements = statements,
    parameter  = parameter
  ), sources, seq_along(statements))
  if(!is.null(region_posterior)){
    statement <- region_posterior$statement
    regions <- .as_hypothesis_quantities(region_posterior$posterior, prior = NULL, statements = list(statement),
                                         parameter = region_posterior$parameter)
    if(length(quantities) != 1L || length(regions) != 1L){
      stop("Internal error: a nested point and applied region must have one scalar target.", call. = FALSE)
    }
    quantities[[1L]]$applied_region <- regions[[1L]]
    quantities[[1L]]$applied_side <- if(statement$left$type == "region") statement$left else statement$right
  }

  rows <- list()
  log_results <- numeric()
  numerical_diagnostics <- prior_numerical_diagnostics <- list()
  row_labels <- character()
  row_statements <- integer()
  inexact_priors <- character()
  row_i <- 1L
  # the refusals of the statements that depend on an improper prior, all
  # collected before one refusal names them
  refusals <- list()
  for(hyp_i in seq_along(statements)){
    for(quantity_i in seq_along(quantities)){
      result <- .bt_hypothesis_improper_try(.hypothesis_BF_compute(
        quantity       = quantities[[quantity_i]],
        statement      = statements[[hyp_i]],
        density_method = density_method,
        allow_unavailable = length(quantities) > 1L
      ), sources[[hyp_i]], hyp_i)
      if(inherits(result, "BayesTools_hypothesis_improper_prior")){
        refusals[[length(refusals) + 1L]] <- result
        next
      }
      log_results[[row_i]] <- if(is.null(result$log_BF)) log(result$BF) else result$log_BF
      numerical_diagnostics[row_i] <- list(result$numerical_diagnostics)
      prior_numerical_diagnostics[row_i] <- list(result$prior_numerical_diagnostics)
      rows[[row_i]] <- .hypothesis_BF_row(
        quantity = quantities[[quantity_i]],
        result   = result
      )
      inexact_priors <- c(inexact_priors, result[["inexact_prior"]])
      row_labels[[row_i]]     <- quantities[[quantity_i]][["label"]]
      row_statements[[row_i]] <- hyp_i
      row_i <- row_i + 1L
    }
  }
  .bt_hypothesis_improper_stop_all(refusals, sources)

  out <- do.call(rbind, rows)
  rownames(out) <- .hypothesis_BF_row_names(row_labels, row_statements)
  raw_BF <- out[["BF"]]
  out[["BF"]] <- .format_BF_from_log(log_results, logBF = logBF, BF01 = BF01,
    BF = raw_BF, diagnostics = numerical_diagnostics)
  attr(out[["BF_error"]], "name") <- "error%(BF)"

  warnings <- .hypothesis_BF_table_warnings(out)
  out      <- out[, columns, drop = FALSE]

  attr(out, "raw_BF")   <- raw_BF
  attr(out, "raw_log_BF") <- log_results
  attr(out, "numerical_diagnostics") <- numerical_diagnostics
  attr(out, "prior_numerical_diagnostics") <- prior_numerical_diagnostics
  attr(out, "hypothesis_ast") <- hypothesis
  attr(out, "row_statement")  <- row_statements
  attr(out, "logBF")    <- logBF
  attr(out, "BF01")     <- BF01
  attr(out, "type")      <- .hypothesis_BF_table_types(colnames(out))
  attr(out, "warnings")  <- warnings
  attr(out, "rownames")  <- TRUE
  class(out) <- c("BayesTools_table", "BayesTools_hypothesis_BF", "data.frame")

  if(length(inexact_priors) > 0L){
    .hypothesis_warn_inexact_ordinate(unique(inexact_priors))
  }

  return(out)
}


.hypothesis_density_method <- function(density_method){

  return(posterior_density_method_match(
    density_method,
    allowed = c("KDE", "normal", "precomputed"),
    name    = "density_method"
  ))
}


#' @rdname hypothesis_BF
#' @exportS3Method hypothesis_BF BayesTools_fit
hypothesis_BF.BayesTools_fit <- function(posterior, hypothesis, namespace = NULL,
                                         component = NULL,
                                         transform_scaled = FALSE,
                                         conditional = TRUE, logBF = FALSE,
                                         BF01 = FALSE, seed = NULL,
                                         density_method = "KDE",
                                         density_control = NULL,
                                         n_samples = 10000,
                                         include_densities = FALSE, include_probabilities = FALSE,
                                         include_method = FALSE, apply_modifiers = FALSE,
                                         include_pairwise = FALSE, ...){

  .hypothesis_model_warn_unused_dots(
    dots    = list(...),
    allowed = character(),
    caller  = "hypothesis_BF()"
  )

  hypothesis_BF_model(
    object              = posterior,
    hypothesis          = hypothesis,
    namespace           = namespace,
    component           = component,
    transform_scaled    = transform_scaled,
    apply_modifiers     = apply_modifiers,
    conditional         = conditional,
    logBF               = logBF,
    BF01                = BF01,
    seed                = seed,
    density_method      = if(missing(density_method)) NULL else density_method,
    density_control     = density_control,
    n_samples           = n_samples,
    include_densities   = include_densities,
    include_probabilities = include_probabilities,
    include_method      = include_method,
    include_pairwise    = include_pairwise
  )
}


#' @rdname hypothesis_BF
#' @param x a hypothesis Bayes factor table.
#' @param row.names optional row names for the complete exported frame.
#' @param optional logical; exported column names are always syntactic and unique.
#' @details Data-frame coercion returns a plain long frame with leading
#' \code{component}, \code{parameter} (the displayed row identity), and
#' \code{warning} fields. Statistical values retain full precision. Bayes-factor
#' names are \code{BF10}, \code{BF01}, \code{logBF10}, or \code{logBF01}
#' according to the displayed column attributes; \code{BF_error} retains its
#' existing percent relative-error units. Declared nonmissing bounds are in
#' \code{BF_bound_operator}. Unmatched/global warnings have component
#' \code{"hypothesis/warnings"}. Compact printing retains its existing layout.
#' \code{cbind()} binds the displayed columns of hypothesis tables (with their
#' row names, at full precision) into a plain data frame.
#' @exportS3Method
as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL,
                                                  optional = FALSE, ...){

  parameters <- rownames(x)
  warnings <- attr(x, "warnings", exact = TRUE)
  warning_names <- names(warnings)
  if(is.null(warning_names)) warning_names <- rep(NA_character_, length(warnings))
  row_warnings <- vapply(parameters, function(parameter){
    matches <- !is.na(warning_names) & warning_names == parameter
    .hypothesis_collapse_warning(warnings[matches])
  }, character(1))
  out <- data.frame(component = rep("hypothesis", nrow(x)),
                    parameter = parameters, warning = unname(row_warnings),
                    stringsAsFactors = FALSE)
  visible <- lapply(x, function(column){
    if(inherits(column, "BayesTools_BF")) column <- as.numeric(column)
    for(attribute in c("name", "logBF", "BF01", "bound_operator")){
      attr(column, attribute) <- NULL
    }
    column
  })
  visible_names <- names(x)
  bf <- which(visible_names == "BF")
  bf_name <- character()
  bound_index <- integer()
  if(length(bf) == 1L){
    bf_column <- x[[bf]]
    visible_names[bf] <- paste0(if(isTRUE(attr(bf_column, "logBF"))) "log" else "",
                                if(isTRUE(attr(bf_column, "BF01"))) "BF01" else "BF10")
    bf_name <- visible_names[bf]
    bound <- attr(bf_column, "bound_operator", exact = TRUE)
    if(!is.null(bound) && any(!is.na(bound) & nzchar(bound))){
      visible <- c(visible, list(bound))
      visible_names <- c(visible_names, "BF_bound_operator")
      bound_index <- length(visible)
    }
  }
  other_columns <- setdiff(seq_along(visible), c(bf, bound_index))
  normalized <- make.names(c(names(out), bf_name, visible_names[bound_index],
                             visible_names[other_columns]), unique = TRUE)
  visible_names[other_columns] <- tail(normalized, length(other_columns))
  names(visible) <- visible_names
  for(name in names(visible)) out[[name]] <- visible[[name]]
  unmatched <- is.na(warning_names) | !nzchar(warning_names) |
    !warning_names %in% parameters
  if(any(unmatched)){
    extra <- out[rep(NA_integer_, sum(unmatched)), , drop = FALSE]
    extra$component <- "hypothesis/warnings"
    extra$parameter <- warning_names[unmatched]
    extra$parameter[is.na(extra$parameter) | !nzchar(extra$parameter)] <- NA_character_
    extra$warning <- as.character(warnings[unmatched])
    out <- rbind(out, extra)
  }
  # the pairwise comparisons of statements with more than two hypotheses
  pairwise <- attr(x, "pairwise", exact = TRUE)
  if(!is.null(pairwise)){
    extra <- as.data.frame(pairwise)
    extra$component <- sub("^hypothesis", "hypothesis/pairwise", extra$component)
    columns <- union(names(out), names(extra))
    for(name in setdiff(columns, names(out))) out[[name]] <- rep(NA, nrow(out))
    for(name in setdiff(columns, names(extra))) extra[[name]] <- rep(NA, nrow(extra))
    out <- rbind(out, extra[, names(out), drop = FALSE])
  }
  rownames(out) <- row.names
  out
}

#' @exportS3Method
cbind.BayesTools_hypothesis_BF <- function(..., deparse.level = 1){

  arguments <- lapply(list(...), function(x){
    if(inherits(x, "BayesTools_hypothesis_BF")) .BayesTools_table_plain_frame(x) else x
  })
  do.call(cbind, c(arguments, list(deparse.level = deparse.level)))
}

