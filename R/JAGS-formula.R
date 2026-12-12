#' @title Create JAGS formula syntax and data object
#'
#' @description Creates a JAGS formula syntax, prepares data input, and
#' returns modified prior list for further processing in the \code{JAGS_fit}
#' function.
#'
#' @param formula formula specifying the right hand side of the assignment (the
#' left hand side is ignored), or a `BayesTools_random_effects` object returned
#' by [random_effects_formula()]. If the formula suppresses the intercept with
#' \code{0 +} or \code{-1}, it is converted to include an intercept with a
#' spike(0) prior. The formula can have a \code{"coding"} attribute,
#' \code{"declared"} (the default) or \code{"R"}, that sets the coding of its
#' fixed-effect terms and random-coefficient blocks (see the Details of
#' [JAGS_formula()]).
#' The formula can also have a \code{"log(intercept)"} attribute set to \code{TRUE}
#' to generate syntax of the form \code{log(intercept) + sum(beta_i * x_i)}, which
#' is useful for parameters that must be positive (e.g., standard deviation).
#' In that case, the intercept prior must have strictly positive support.
#' @param parameter valid unindexed JAGS node name of the parameter to be
#' created with the formula
#' @param data data.frame containing predictors included in the formula. A
#' logical predictor is coded by its \code{TRUE} indicator (\code{FALSE} = 0,
#' \code{TRUE} = 1, whatever \code{options(contrasts)}; the design of an
#' existing fit is rebuilt with the coding it recorded, see Details). This
#' covers the logical's own coding in every coding mode; the factors of a term
#' that contains it follow the mode (e.g., \code{~ g + flag:g} has two
#' \code{g:flag} columns with declared coding and three, as in BayesTools
#' 0.5.0, with R coding). In a fixed formula of either coding, a term in which
#' \code{model.matrix()} would code the logical by one indicator per level
#' (e.g., \code{flag:g} without \code{g}, \code{flag:x} without \code{x}, or
#' \code{~ 0 + flag} with R coding) is unavailable. In a random-effect term,
#' only such an interaction with a factor is unavailable; other terms keep
#' that indicator coding, as in BayesTools 0.5.0 (\code{(flag:x | id)} has
#' the columns \code{flagFALSE:x} and \code{flagTRUE:x}). None of this
#' applies when \code{formula_scale} standardizes the predictor, which makes
#' it numeric. Otherwise convert the predictor to a factor or to numeric 0/1.
#' @param prior_list named list of prior distribution of parameters specified within
#' the \code{formula}. A named [formula_inclusion()] entry can gate whole
#' terms and apply dilution jointly with existing inclusion priors.
#' The name \code{"intercept"} is reserved for the intercept:
#' no other predictor or prior name may contain the substring \code{"intercept"}.
#' When suppressing the intercept in the formula, an
#' "intercept" prior can be explicitly specified; otherwise,
#' \code{prior("spike", list(0))} is
#' automatically added, or \code{prior("spike", list(1))} when the formula uses
#' the \code{"log(intercept)"} attribute. The list can also include two special entries:
#' \describe{
#'   \item{\code{"__default_continuous"}}{A prior to use for any continuous predictors
#'     (including the intercept) that are not explicitly specified in the prior list.
#'     This can also be a zero-argument function returning a prior object; in that
#'     case it is evaluated only if a missing continuous term needs the default.}
#'   \item{\code{"__default_factor"}}{A prior to use for any factor predictors
#'     (including interactions involving factors) that are not explicitly specified
#'     in the prior list. This can also be a zero-argument function returning a prior
#'     object; in that case it is evaluated only if a missing factor term needs the
#'     default.}
#' }
#' These default priors allow for more concise specification when many predictors
#' share the same prior distribution. A named [prior_g()] group gives
#' several continuous terms a joint prior based on their centred design.
#' For continuous formula terms,
#' \code{prior_none()} is canonicalized to a point prior at zero. On a factor
#' term, a point prior at zero or \code{prior_none()} fixes every coefficient
#' at zero, declares no contrast, and takes no part in the coding of the
#' formula: the contrasts of the factors (treatment for a factor that no other
#' term declares) and the codes of the other terms are resolved without it,
#' and the term's columns are the products of the codes the term has (its
#' factors' contrasts, or level indicators where the term codes a factor by
#' levels). It compiles as the zero spike
#' \code{prior_factor("spike", list(0), contrast = )} that gives the formula
#' the same codes, keeping its \code{prior_weights}. Where no such spike
#' exists (the term's factors are coded by different contrasts), the term
#' keeps its codes and its spike is summarized in the orthonormal, else
#' mean-difference, else treatment contrast among them. No spike has an
#' ordered contrast, so a term coded by ordered contrasts only, which no such
#' spike gives, is refused with class \code{BayesTools_ordered_unavailable},
#' whose message names a prior that compiles. A plain point prior at another
#' value is refused on a factor term.
#' The prior of a fixed-effect formula term can carry a \code{"multiply_by"}
#' attribute (a number, also given as the text of one number such as
#' \code{"2"}, which is that number; the name of another parameter; or an
#' expression of model parameters, model data and finite numbers such as
#' \code{"sigma + 1"} or \code{"exp(k)"}) that multiplies
#' the term's contribution to the linear predictor; an expression is written to
#' the model in parentheses, \code{(sigma + 1) * mu_x * x[i]}. Only the JAGS model
#' evaluates an expression: the R functions that need the multiplier's value
#' (formula evaluation and prediction, bridge sampling, the original scale of
#' standardized predictors, prior laws of effective coefficients, hypothesis
#' tests, and mixed posteriors) refuse it with class
#' \code{BayesTools_formula_multiplier_expression} (parent
#' \code{BayesTools_formula_multiplier}; fields \code{parameter}, \code{term},
#' and \code{expression}); define the expression as a node of the model and name
#' that node instead. A multiplier that is none of these (such as
#' \code{"Inf + 1"}, or a token that JAGS does not read as a number) is
#' refused with class
#' \code{BayesTools_formula_multiplier_invalid} (same parent; field
#' \code{term}, and \code{expression} for an expression). The intercept prior cannot be
#' scaled and a \code{"multiply_by"} attribute on it is an error. For a mixture,
#' spike-and-slab or ordered prior, set the attribute on that prior itself; a
#' prior nested in it (a mixture component, the slab, spike or inclusion prior,
#' the total or the allocation of an ordered prior) carrying one is refused with
#' class \code{BayesTools_formula_multiplier_placement} (same parent; fields
#' \code{term} and \code{placement}), as is one on a
#' \code{prior_regularized()} declaration, whose term priors do not carry
#' it. The same attribute \code{m} on a random-effect SD
#' prior states the SD in units of the multiplier: the random effects have the
#' SD \code{m * sd}, and the SD parameter keeps its declared prior (see
#' [prior_random()]).
#' @param formula_scale \code{TRUE}, \code{FALSE}, or a named list specifying whether to
#' standardize continuous predictors. If \code{NULL} (default) or \code{FALSE}, no
#' standardization is applied; \code{TRUE} standardizes every continuous predictor. If a
#' named list is provided, continuous predictors with \code{TRUE} values will be
#' standardized (mean-centered and scaled by standard deviation). The intercept is never
#' standardized. Scaled
#' predictors are centered in every fixed and random term, including terms
#' without a free intercept, so the model is specified on the standardized
#' scale; see Details. If [R2_model()] specifies row weights, all selected
#' predictors in this formula use the weighted mean and frequency-weighted
#' sample SD, with variance denominator \code{sum(weights) - 1}.
#' @param prior_random optional `prior_random()` object defining random-effect
#' standard-deviation, covariance, monitoring, and prediction policies. Required
#' when \code{formula} contains random effects.
#' @param random_effects_compile optional `random_effects_compile()` object
#' specifying which resolved random-effect blocks should be compiled as sampled
#' random effects and which should be compiled as structural marginalized
#' blocks.
#'
#' @details When a formula suppresses the intercept with \code{0 +} or
#' \code{-1}, the function adds an intercept back to the compiled formula and
#' includes a point prior that contributes zero on the formula scale: spike(0)
#' ordinarily and spike(1) for a log-transformed intercept.
#'
#' Scaling with \code{formula_scale} replaces a continuous predictor \eqn{x}
#' by \eqn{(x - m) / s} in every term, where \eqn{m} and \eqn{s} are its mean
#' and standard deviation in the fitting data. Centering also applies to terms
#' without a free intercept, which is intended: the model is specified on the
#' standardized scale. For example, \code{~ 0 + x} with a scaled \code{x} fits
#' \eqn{\mu = b (x - m) / s}, a line through \eqn{(m, 0)} rather than through
#' the origin; on the original scale its slope is \eqn{b / s} and its implied
#' intercept is \eqn{-b m / s}. Original-scale summaries
#' (\code{transform_scaled = TRUE}) report that implied intercept although the
#' standardized intercept is fixed at zero. When the formula's own columns
#' span the constant, they take that shift instead and the original-scale
#' intercept stays zero: in \code{~ 0 + g + x} with \code{g} coded by level
#' indicators (R coding, or an independent prior), the fitted
#' \eqn{a_k + b (x - m) / s} has the original-scale level coefficients
#' \eqn{a_k - b m / s} and slope \eqn{b / s}. Every coefficient that takes a
#' shift must hold it, not only a level coefficient: with \code{multiply_by},
#' it takes the shift in its own units where its multiplier is a nonzero
#' number (also a parameter fixed at a nonzero value) or that of the
#' coefficient whose shift it takes. Where the own columns cannot hold the
#' shift (\code{~ 0 + x}, \code{g} coded by treatment contrasts, or a
#' receiving coefficient whose multiplier is zero or another parameter, which
#' can be zero on some draws, whatever its prior) or cannot hold it uniquely
#' (\code{~ 0 + g + h + x} with both \code{g} and \code{h} coded by level
#' indicators), the transformation of the formula with its intercept applies
#' to every draw as before: it reports the induced intercept, or stops where
#' it stopped before. For example, in \code{~ 0 + g + x * z} with \code{x} and
#' \code{z} scaled, \code{x} takes the shift of \code{x:z}, so a multiplier
#' parameter on \code{x} alone, even with a strictly positive prior, reports
#' the shifts of the levels as the induced intercept. This applies to
#' formulas without an intercept whose intercept prior is the structural zero
#' (a point at the number 0, or \code{prior_none()}), fitted with this
#' version. Likewise, a random-effect block
#' without a random intercept, such as \code{(0 + x | g)}, fits group
#' contributions \eqn{u (x - m) / s}. It implies an original-scale random
#' intercept \eqn{-u m / s} (SD \eqn{\tau |m| / s} for a scaled-slope SD
#' \eqn{\tau}), perfectly correlated with the original-scale slope
#' \eqn{u / s}; random-effect summaries report the block's own coefficients,
#' such as \code{sd(x)} \eqn{= \tau / s}, and not this implied intercept.
#' Leave a predictor unscaled when a line or group slope through the origin of
#' \eqn{x} is intended.
#'
#' Independence of random-effect coefficients is likewise specified on the
#' centered scale. An independent block such as \code{(1 + x || g)} (or a
#' \code{diag()} block) with a scaled \code{x} has independent
#' group coefficients \eqn{u_0} and \eqn{u_1} with SDs \eqn{\tau_0} and
#' \eqn{\tau_1}. On the original scale, the group intercept
#' \eqn{u_0 - u_1 m / s} and slope \eqn{u_1 / s} are correlated with
#' \deqn{\rho = -\frac{\tau_1 m / s}{\sqrt{\tau_0^2 + (\tau_1 m / s)^2}},}{rho = -(tau_1 m / s) / sqrt(tau_0^2 + (tau_1 m / s)^2),}
#' for example \eqn{\rho \approx -0.93}{rho = -0.93} for equal SDs and
#' \eqn{m / s = 2.5}. The original-scale summaries of such a block report its
#' SDs, \eqn{\sqrt{\tau_0^2 + (\tau_1 m / s)^2}}{sqrt(tau_0^2 + (tau_1 m / s)^2)}
#' and \eqn{\tau_1 / s}, but no
#' correlation, because the block has no correlation parameter. Use a
#' correlated block, such as \code{(1 + x | g)}, to estimate the correlation,
#' or leave \code{x} unscaled for independence on the original scale.
#'
#' A homogeneous-SD block (\code{id()}, \code{random(covariance = "id")}, or
#' \code{diag(..., hom = TRUE)}) shares one SD among its columns, which cannot
#' carry the different original-scale SDs of the columns. A homogeneous block
#' with more than one column that contains a column of a scaled predictor is
#' therefore refused by \code{JAGS_formula()}, whether its shared SD is sampled
#' or fixed by a point prior: use a heterogeneous block, or leave the predictor
#' unscaled. Single-column homogeneous blocks, such as
#' \code{id(0 + x | g)}, are not affected.
#'
#' Factor contrasts are owned by [prior_factor()] and stored formula metadata,
#' not inferred from which terms the formula has. The fixed-effect terms and
#' random-coefficient blocks of a formula follow one of two codings, set by the
#' formula attribute \code{"coding"} (the fixed-effect terms are described
#' first; random-coefficient blocks below):
#' \describe{
#'   \item{\code{"declared"} (the default, also without the attribute)}{The
#'     design columns of a term depend only on the term and on the coding of
#'     its factors: they are the row-wise products of the columns of its
#'     components, a continuous predictor contributing its column and a factor
#'     the columns of its contrast (one fewer than its levels for treatment,
#'     mean-difference, and orthonormal contrasts, one per level for the
#'     independent contrast). Which other terms the formula has never changes
#'     a term's columns, so an omitted intercept or lower-order term is a
#'     structural zero in that basis. For example, \code{~ g + g:x} is
#'     \code{~ g * x} with the coefficient of \code{x} fixed at zero: under
#'     treatment contrasts the slope of the reference level of \code{g} is
#'     zero, and under mean-difference or orthonormal contrasts the average
#'     slope is zero. Likewise, \code{~ 0 + group} is \code{~ group} with a
#'     structural zero intercept. All terms of a factor share one contrast,
#'     and their priors must agree on it; the one exception is a term whose
#'     prior declares \code{prior_factor(contrast = "independent")}, which
#'     codes every factor of the term by level indicators (e.g., one slope per
#'     level of \code{g} in \code{g:x}, one coefficient per cell of \code{g}
#'     and \code{h} in \code{g:h}) whatever the other terms of the formula, so
#'     \code{~ g:h}, \code{~ g + g:h}, and \code{~ g * h} give the same level
#'     cells of \code{g:h} with the same public labels (their raw column names
#'     can differ). When a term in which a factor is the only factor (its main
#'     effect, or a term such as \code{g:x}) declares a contrast, with or
#'     without the main effect in the formula, the other priors on an
#'     interaction of several factors do not take part in that factor's
#'     agreement and take its contrast, whatever their class. Regularized
#'     interaction priors ([prior_regularized()]) keep their own contrast
#'     resolution.}
#'   \item{\code{"R"} (\code{attr(formula, "coding") <- "R"})}{The design is
#'     the one \code{stats::model.matrix()} builds for the written formula
#'     with the factors' contrasts, including its level-indicator coding of a
#'     factor whose lower-order term is missing (\code{g} in the \code{g:x}
#'     term of \code{~ g + g:x}) and of the first factor of a formula without
#'     an intercept (\code{~ 0 + g}); the structural zero intercept is kept.
#'     Where R codes a factor by level indicators, a treatment prior applies
#'     its distribution to each level coefficient and the term records the
#'     independent coding for that factor, while mean-difference,
#'     orthonormal, and ordered priors are unavailable (a mean-difference or
#'     orthonormal point mass at zero is accepted). The contrast agreement is
#'     that of BayesTools 0.5.0: only a main effect exempts the interactions
#'     of several factors from it. For a formula with an
#'     intercept, this is the coding of BayesTools 0.5.0. Without an
#'     intercept, the level cells absorb the intercept, and R-squared budget
#'     priors ([prior_R2()]) are unavailable.}
#' }
#' A term gets one coefficient per level of a factor with an independent
#' prior on that term, or with R coding of a formula that omits the term's
#' lower-order term. With declared coding, a term that codes a factor by
#' treatment contrasts while the formula has no term for it without that
#' factor (the intercept, for a main effect) fixes the reference level's
#' coefficient at zero; \code{JAGS_formula()} and \code{JAGS_fit()} then
#' signal one message per formula listing those terms (see Conditions), unless
#' the term's prior is a point mass at zero.
#'
#' A random-coefficient block (\code{id()}, \code{diag()}, \code{us()} /
#' \code{un()}, plain and double bars) takes the coding of the formula it is
#' written in. It codes each factor by one contrast in all its terms: the
#' block contrast (\code{random_block(contrasts = )}), otherwise the factor's
#' fixed-effect contrast, otherwise treatment. With declared coding, the
#' columns of a block term are the row-wise products of its components'
#' columns, whichever other terms the block has, and an omitted block intercept
#' or lower-order term is a structural zero: no random effect in that
#' direction. For example, \code{us(1 + g + g:x | id)} has the same \code{g}
#' and \code{g:x} columns as \code{us(1 + g * x | id)} (one fewer than the
#' levels of \code{g} for a treatment, mean-difference, or orthonormal
#' contrast), and \code{us(0 + g | id)} has the columns of the contrast of
#' \code{g} without a random intercept. There is no per-term exception in a
#' block: a block gets one random coefficient per level of a factor with an
#' independent block contrast
#' (\code{random_block(contrasts = c(g = "independent"))}), or with R coding.
#' With R coding, the block design is the one \code{stats::model.matrix()}
#' builds for the written block formula with the block contrasts, including
#' its level-indicator coding of a factor whose lower-order term is missing
#' from the block and of the first coded variable of a block without an
#' intercept, except that a logical predictor keeps its coding of BayesTools
#' 0.5.0 (\code{diag(0 + flag + g | id)} has the columns \code{flagTRUE},
#' \code{gb}, and \code{gc}); the random-effect SD priors then apply to those
#' level columns. For a block with
#' an intercept, this is the coding of BayesTools 0.5.0. The declared-coding
#' message also lists the treatment-coded block terms without their
#' lower-order term (the block intercept, for a main effect), unless their SDs
#' are point masses at zero (also through the SD of a variance allocation).
#' Only factors follow the coding: a logical
#' predictor of a block keeps the coding and refusals of BayesTools 0.5.0 in
#' both codings (see the \code{data} argument). The index of a structured block
#' (\code{cs()}, \code{hcs()}, \code{ar1()} / \code{ar()}, \code{har()},
#' \code{car()}) is an argument of its structure, not a formula term: it is
#' coded by one indicator per level (or by the CAR coordinates) in both
#' codings.
#'
#' A formula recompiled for an existing fit (by [JAGS_bridgesampling()], or by
#' [JAGS_formula_draws()] for draws that carry its design) takes the fitted
#' coding. The designs of fits saved by BayesTools 0.5.0 or earlier, which
#' record no coding, are rebuilt with the coding of that version (R's coding
#' of the formula with its intercept added), so they need no refit. An
#' explicit \code{"coding"} attribute of a recompiled formula must give the
#' fitted coding (see Conditions). Every rebuild of a stored design (these
#' routes, replay, prediction, and the unscaling of a fit's coefficients)
#' codes a logical predictor by the contrast the design recorded: BayesTools
#' 0.5.0 recorded the session's \code{options(contrasts)}, for example
#' \code{contr.sum} (a column \code{flag1} with \code{FALSE} = 1 and
#' \code{TRUE} = -1). Functions that receive a \code{formula_scale} without
#' its fit ([transformed_prior_density()], [plot_transformed_prior()],
#' [ensemble_estimates_table()]) rebuild the fixed-effect design with
#' \code{FALSE} = 0 and \code{TRUE} = 1, and refuse a saved fit whose logical
#' columns are named otherwise (such as \code{flag1}) with an error of class
#' \code{BayesTools_refit_required}.
#'
#' Limitations:
#' \itemize{
#'   \item In R coding, a treatment prior declared for differences from the
#'     reference level applies to level coefficients where R codes the factor
#'     by level indicators (the cell means of \code{~ 0 + g}, which play the
#'     role of the intercept).
#'   \item R coding describes the written formula only. Terms removed by model
#'     averaging (spike or point priors at zero) are zeros in the fitted
#'     basis, so a submodel equals the formula with the term removed only in
#'     declared coding.
#'   \item R coding inherits the order dependence of R's coding of
#'     no-intercept formulas with several factors, and its overparameterized
#'     designs.
#'   \item Under treatment contrasts, an omitted term in declared coding fixes
#'     a coefficient of the reference level, which depends on the choice of
#'     the reference level; in a random-coefficient block, the reference level
#'     then has no random effect in that direction.
#'   \item In R coding, a random-coefficient block without an intercept codes
#'     its first coded variable by level indicators, so \code{us(0 + g | id)}
#'     has one random coefficient per level whatever the block contrast
#'     (BayesTools 0.5.0 kept the contrast, as declared coding does); a
#'     logical predictor keeps its coding of BayesTools 0.5.0 instead
#'     (\code{diag(0 + flag + g | id)} has the columns \code{flagTRUE},
#'     \code{gb}, and \code{gc}, where \code{stats::model.matrix()} gives
#'     \code{flagFALSE}, \code{flagTRUE}, \code{gb}, and \code{gc}). An
#'     ordered block contrast is then replaced by the level columns, and an
#'     ordered SD prior for them is refused, whatever its number of
#'     coefficients (use declared coding to keep the ordered basis).
#'     With a block intercept, R coding keeps the treatment of ordered
#'     contrasts of BayesTools 0.5.0.
#'   \item In declared coding, a \code{us()} block in which a mean-difference
#'     or orthonormal factor of three or more levels is coded by its contrast
#'     in several terms, such as \code{us(1 + g + g:x | id)}, has several
#'     exchangeable units and is refused (see [prior_random()]). BayesTools
#'     0.5.0 accepted it by coding \code{g:x} by level slopes; use
#'     \code{diag()}, a treatment or independent block contrast, or R coding,
#'     which codes such a block with an intercept as BayesTools 0.5.0 did.
#' }
#'
#' When using default priors (\code{"__default_continuous"} or \code{"__default_factor"}),
#' explicitly specified priors for individual terms take precedence over the defaults.
#' The defaults are only applied to terms that are not already in the prior list.
#'
#' Formula random effects require \code{prior_random}. Random-effect SD priors in
#' \code{prior_list} using \code{"term|group"} names are no longer supported.
#' An R-squared budget declared with \code{prior_R2(random = R2_random())} owns
#' the random-effect SDs of the formula: each SD is a deterministic node of the
#' budget in residual-SD units (see [prior_R2()]), the blocks keep their
#' covariance structure and correlation prior from \code{prior_random}, and an
#' SD prior, an SD source, a variance allocation, or the \code{"centered"}
#' parameterization of such a block is refused (\code{"auto"} is
#' noncentered). A budget without \code{random} is unavailable in a formula
#' with random effects.
#' A \code{"multiply_by"} attribute \code{m} on a random-effect SD prior
#' multiplies the effective SD of the columns whose SD it owns,
#' \code{<block>_xRE_STDx[j] = m * sd}, which scales the latent effects,
#' coefficients, and covariances in every compile mode and parameterization;
#' the SD parameter keeps its declared prior and scale. The fitted design
#' records the multiplier of each column's SD (\code{sd_multiply_by}). On a
#' correlation, allocation weight or inclusion prior, or a component of a
#' prior, the attribute is refused with class
#' \code{BayesTools_random_effects_multiply_by} (see [prior_random()]).
#' Fixed formulas support literal data-column names and standard formula
#' operators, including interaction expansion such as \code{(x + z)^2} with
#' literal whole degrees from 2 through \code{.Machine$integer.max}.
#' Degree 0 or 1 and symbolic degrees retain the base-R formula refusal.
#'
#' A numeric column can enter as \code{log(x)}, \code{I(x^2)} or
#' \code{poly(x, degree)}. Supply a positive integer literal for the degree.
#' The logarithm needs positive values. The default polynomial basis is
#' orthogonal on the training rows, as in [stats::poly()]. Prediction uses
#' the fitted basis even on a single new row. Use \code{raw = TRUE} for
#' powers of the original column. A polynomial is one term, with one
#' coefficient per column. For example, assign a prior to \code{"poly(x, 2)"}
#' with \code{prior("mnormal", list(mean = 0, sd = 1, K = 2))} or include
#' the term in a [prior_R2()] budget. A budget gate controls the whole
#' polynomial. A polynomial with multiple columns cannot share a term with
#' a factor. Other matrix-valued predictors are unavailable.
#'
#' Name each transformed predictor by its formula label in the prior list
#' and in a named \code{formula_scale} list. Standardization follows the
#' transformation, separately for each basis column. Original-scale designs
#' and coefficients refer to the unstandardized transformed predictors.
#' [JAGS_parameter_names()] gives the corresponding JAGS names.
#' Unsupported calls, dot expansion and \code{offset()} are rejected.
#' The BayesTools \code{expression(...)} facility accepts finite
#' numeric constants, formula or model data, JAGS-style \code{i} indexing,
#' sampled scalar or one-dimensional indexed parameters, arithmetic operators,
#' and \code{abs()}, \code{exp()}, \code{log()}, or \code{sqrt()}. Expressions
#' retain literal JAGS indexing: users must write \code{x} or \code{x[i]} as
#' required by the JAGS data shape. Their parsed syntax and dependencies are
#' persisted and replayed draw by draw during prediction and marginal-
#' likelihood reconstruction. Parameter dependencies must be owned by a prior
#' or declared through \code{add_parameters}; opaque deterministic nodes and
#' formula-output dependencies are rejected by \code{JAGS_fit()} because their
#' defining JAGS graph is unavailable during replay.
#' Random-effect coefficient formulas also support \code{log(x)} and
#' \code{I(x^2)}. Polynomial random slopes are unavailable. Grouping terms
#' support variables, \code{:} interactions, and \code{/} nesting.
#'
#' Random-effect structures have two left-side grammars. `id()`, `diag()`, and
#' `us()` / `un()` use a coefficient formula, so `1`, `0`, and `-1` control the
#' random intercept and slopes or interactions generate coefficient columns.
#' Plain bars default to `us()` and double bars to `diag()`. A factor's concrete
#' random basis is inherited from resolved contrast metadata by default and can
#' be set for one block with `random_block(contrasts = ...)`; the formula's
#' coding governs its block terms (see above).
#'
#' `cs()` / `hcs()`, `ar1()` / `ar()` / `har()`, and `car()` instead use a
#' structure-owned index specification. They reject intercept controls and
#' block contrast overrides. See [random_effects_formula()] and
#' [prior_random()] for their index and covariance contracts.
#'
#' Each random-effect term is a block named by its \code{name =} argument
#' (\code{us(1 | g, name = "site")}, \code{random(1 | g, name = "site")}), or
#' else after its grouping factor; characters other than letters, digits, and
#' \code{_} become \code{_} (\code{g1:g2} is named \code{g1_g2}, and
#' \code{name = "g.1"} gives \code{g_1}). A nested term such as
#' \code{(1 | g/h)} is a block per level, named after each level (\code{h_g}
#' and \code{g}); its \code{name} goes to each level with the level appended
#' (\code{name = "a"} gives \code{a_h_g} and \code{a_g}). The block name
#' addresses the block in
#' [prior_random()], parameter names and labels, and \code{blocks} arguments.
#' Several terms without \code{name} on one grouping factor, such as
#' \code{(1 | g) + (0 + x | g)}, are named as \pkg{lme4} names them, with
#' \code{_} for its \code{.}: the first keeps the name \code{g} and the
#' following ones are \code{g_1}, \code{g_2}, ... in formula order. This holds
#' only when \code{prior_random} addresses no block by name (see
#' [prior_random()]); otherwise such terms must be named. Block names must be
#' unique: an automatic name that equals another block name is refused.
#'
#' Categorical predictor and grouping levels must not contain BayesTools'
#' reserved internal tokens, such as \code{__xXx__}.
#' The predictor name \code{intercept} is reserved for the formula intercept,
#' in fixed-effect terms and in random-effect blocks alike.
#'
#' @section Conditions:
#' Refusals that callers may need to tell apart are errors of class
#' \code{BayesTools_formula_transform_unavailable} (parents \code{error} and
#' \code{condition}); their \code{reason} field names the cause:
#' \itemize{
#'   \item \code{"single_level_factor"}: a factor with a single level in the data
#'     has no contrasts to code (the field \code{predictor} names it). The index
#'     of a \code{cs()}, \code{hcs()}, \code{ar1()}, or \code{har()} block is coded
#'     by one indicator per level and may have a single level.
#'   \item \code{"logical_factor_interaction"}: a logical predictor in an
#'     interaction with a factor that \code{model.matrix()} would code by
#'     indicators, in a fixed formula (either coding) or a random-effect term
#'     (see the \code{data} argument; the fields \code{predictors} and
#'     \code{terms} name them).
#'   \item \code{"logical_indicator_coding"}: a logical predictor in another
#'     fixed-effect term that \code{model.matrix()} would code by indicators
#'     (\code{flag:x} without \code{x}, \code{flag:flag2} without
#'     \code{flag2}, or \code{~ 0 + flag} with R coding; the fields
#'     \code{predictors} and \code{terms} name them).
#'   \item \code{"coding_mismatch"}: a formula recompiled for an existing fit
#'     whose \code{"coding"} attribute does not give the fitted coding (the
#'     field \code{parameter} names the formula parameter).
#'   \item \code{"unsupported_random_factor_contrast"}: a factor used only in a
#'     random-effect block that carries a contrasts matrix or an unsupported
#'     contrast name (the field \code{predictor} names it; set the coding with
#'     \code{random_block(contrasts = )}).
#'   \item \code{"indicator_coded_factor_prior"}: with R coding, a
#'     mean-difference or orthonormal prior (other than a point mass at zero)
#'     on a term that R codes by level indicators, because the formula omits
#'     a lower-order term or the intercept (see Details; the fields
#'     \code{terms} and \code{predictors} name the term and the factors; the
#'     condition also has class \code{simpleError}, as in BayesTools 0.5.0).
#'     An ordered prior on such a term, and in either coding on a term with an
#'     omitted lower-order term, is refused with class
#'     \code{BayesTools_ordered_unavailable}.
#'   \item \code{"homogeneous_scaled_block"}: a homogeneous-SD random block with
#'     a standardized slope (see Details; the fields \code{parameter} and
#'     \code{coordinates} name the formula parameter and the shared SD).
#'   \item \code{"inline_predictor"}: an invalid transformation, a nonfinite
#'     value or a prior incompatible with the polynomial dimension.
#'   \item \code{"basis_dependent_factor_prior"}: the prior of an interaction
#'     term of two or more factors, of which at least one is coded by a
#'     mean-difference or orthonormal contrast, depends on the basis of that
#'     contrast and would not treat the factor levels exchangeably. Only
#'     mean-difference and orthonormal priors, and treatment or independent
#'     priors built from zero-mean untruncated normal and zero spike priors,
#'     are accepted on such a term; when every coded factor has two levels,
#'     treatment and independent priors symmetric about zero are accepted as
#'     well. Other treatment and independent priors and every ordered prior are
#'     refused (the fields \code{terms} and \code{predictors} name the term and
#'     the coded factors; a refused ordered prior also has class
#'     \code{BayesTools_ordered_unavailable}).
#' }
#' Several random-effect terms without \code{name} on one grouping factor
#' (see Details) are refused when \code{prior_random} addresses a block by name
#' (field \code{reason} \code{"named_priors"}) or when one of their automatic
#' names equals another block name (\code{"name_collision"}); the field
#' \code{blocks} names the automatically named blocks concerned. The refusal
#' keeps the class \code{simpleError} and the first sentence,
#' "Random-effect block names must be unique.", of the error that
#' BayesTools 0.5.0 gives for these formulas, and adds the classes
#' \code{BayesTools_random_effect_block_names} and
#' \code{BayesTools_random_effects_error}.
#' Other invalid inputs, including a \code{"coding"} attribute other than
#' \code{"declared"} or \code{"R"} and factor terms whose priors declare
#' conflicting contrasts, stop with ordinary errors.
#'
#' With declared coding, a formula whose treatment-coded terms fix a
#' reference-level coefficient at zero, or whose random-coefficient blocks
#' have treatment-coded terms without their lower-order term (see Details),
#' signals one message of class \code{BayesTools_formula_reference_zero}
#' (parents \code{BayesTools_formula_message}, \code{message}, and
#' \code{condition}) per formula; its fields \code{parameter}, \code{terms},
#' \code{blocks}, and \code{predictors} name the formula parameter, the
#' fixed-effect terms, the random-effect blocks, and the factors. Its field
#' \code{cases} is a data frame with one row per case, in the order of the
#' message, with the character columns \code{term}, \code{factor} (the
#' treatment-coded factor), \code{reference} (its level fixed at zero),
#' \code{block} (the random-effect block, \code{NA} for a fixed-effect term),
#' and \code{omitted} (the omitted lower-order term, such as \code{"x"} or
#' \code{"h:x"}, and \code{"1"} for the intercept), and the logical column
#' \code{omitted_factor} (whether the omitted term holds a factor, so that
#' the reference level has several coefficients fixed at zero).
#' Suppress it with \code{suppressMessages(classes =
#' "BayesTools_formula_reference_zero")}.
#'
#' @examples
#' # simulate data
#' set.seed(1)
#' df <- data.frame(
#'   y      = rnorm(60),
#'   x_cont = rnorm(60),
#'   x_bin  = rbinom(60, 1, .5),
#'   x_fac3 = factor(rep(c("A", "B", "C"), 20), levels = c("A", "B", "C")),
#'   x_fac4 = factor(rep(c("A", "B", "C", "D"), 15), levels = c("A", "B", "C", "D"))
#' )
#'
#' # specify priors with intercept
#' prior_list <- list(
#' "intercept"     = prior("normal", list(0, 1)),
#' "x_cont"        = prior("normal", list(0, .5)),
#' "x_fac3"        = prior_factor("normal",  list(0, 1),  contrast = "treatment"),
#' "x_fac4"        = prior_factor("mnormal", list(0, 1),  contrast = "orthonormal"),
#' "x_fac3:x_fac4" = prior_factor("mnormal", list(0, .5), contrast = "orthonormal")
#' )
#'
#' # create the formula object
#' formula_obj <- JAGS_formula(
#'   formula = ~ x_cont + x_fac3 * x_fac4,
#'   parameter = "mu", data = df, prior_list = prior_list)
#'
#' # using -1 notation (automatically adds spike(0) intercept)
#' prior_list_no_intercept <- list(
#'   "x_fac3" = prior_factor("normal", list(0, 1), contrast = "treatment")
#' )
#' formula_no_intercept <- JAGS_formula(
#'   formula = ~ x_fac3 - 1,
#'   parameter = "mu", data = df, prior_list = prior_list_no_intercept)
#' # Equivalent to specifying intercept = prior("spike", list(0))
#'
#' # using default priors for simpler specification
#' prior_list_defaults <- list(
#'   "__default_continuous" = prior("normal", list(0, 1)),
#'   "__default_factor"     = prior_factor("normal", list(0, 0.5), contrast = "treatment")
#' )
#' formula_defaults <- JAGS_formula(
#'   formula = ~ x_cont + x_fac3,
#'   parameter = "mu", data = df, prior_list = prior_list_defaults)
#' # intercept and x_cont get the default continuous prior
#' # x_fac3 gets the default factor prior
#'
#' # an interaction without its lower-order term under both codings
#' prior_list_slopes <- list(
#'   "intercept"     = prior("normal", list(0, 1)),
#'   "x_fac3"        = prior_factor("normal", list(0, 1), contrast = "treatment"),
#'   "x_fac3:x_cont" = prior_factor("normal", list(0, 1), contrast = "treatment")
#' )
#' # declared coding (the default): the slope of the reference level 'A' is
#' # zero (with a message); 2 slope columns
#' formula_declared <- JAGS_formula(
#'   formula = ~ x_fac3 + x_fac3:x_cont,
#'   parameter = "mu", data = df, prior_list = prior_list_slopes)
#' # R coding: one slope per level, as stats::model.matrix(); 3 slope columns
#' formula_R <- ~ x_fac3 + x_fac3:x_cont
#' attr(formula_R, "coding") <- "R"
#' formula_R <- JAGS_formula(
#'   formula = formula_R,
#'   parameter = "mu", data = df, prior_list = prior_list_slopes)
#'
#' @return \code{JAGS_formula} returns a list containing the formula JAGS syntax,
#' JAGS data object, modified prior_list, and (if standardization was applied) a
#' \code{formula_scale} list with standardization information for back-transformation.
#'
#' @seealso [JAGS_fit()]
#' @export
JAGS_formula <- function(formula, parameter, data, prior_list, formula_scale = NULL,
                         prior_random = NULL, random_effects_compile = NULL){

  public_call <- sys.call()
  .bt_JAGS_formula_report_call(.bt_JAGS_formula_compile(
    formula                = formula,
    parameter              = parameter,
    data                   = data,
    prior_list             = prior_list,
    formula_scale          = formula_scale,
    prior_random           = prior_random,
    random_effects_compile = random_effects_compile
  ), public_call)
}

# Evaluates 'compiled', a call of .bt_JAGS_formula_compile(): the errors that
# the compiler raises with its own call report 'public_call' (the call of
# JAGS_formula() or JAGS_fit()).
.bt_JAGS_formula_report_call <- function(compiled, public_call){

  tryCatch(
    compiled,
    error = function(condition){
      call <- conditionCall(condition)
      if(is.call(call) && identical(call[[1L]], quote(.bt_JAGS_formula_compile))){
        condition$call <- public_call
      }
      stop(condition)
    }
  )
}

# The compiler of JAGS_formula(). 'rebuild' (internal) is the state of a
# formula recompiled for a stored design (see .bt_formula_rebuild_state()):
# its fitted coding mode, including the legacy mode of designs saved by
# BayesTools 0.5.0 or earlier, and the contrasts the stored design recorded
# for its logical predictors, and the parameterizations the top-level
# mean-centering default gave its blocks, which are replayed. 'model_prior_list'
# (internal) holds the declared priors of the model outside the formula under
# their node names (the 'prior_list' of JAGS_fit() and the compiled priors of
# its other formulas); with the compiled priors of the formula's own terms
# they tell the random-effect blocks of a new compilation whether a named SD
# multiplier or the external total of an R-squared budget can be zero (see
# .JAGS_random_effect_formula()).
# 'undeclared_parameterization' (internal) is the top-level parameterization
# of a 'prior_random' that declares none: "noncentered", or what the rules of
# a sampler policy fill (R/JAGS-sampler-policy.R). 'multiplier_data'
# (internal) is the model data of JAGS_fit(), which decides the laws of the
# multipliers of a diluted R-squared budget. With 'fixed_only' (internal) the
# compilation stops before the random-effect blocks and returns the bound
# priors of the formula's terms under their node names ("<parameter>_<term>"),
# which JAGS_fit() binds for every formula before any block is resolved.
.bt_JAGS_formula_compile <- function(formula, parameter, data, prior_list, formula_scale = NULL,
                                     prior_random = NULL, random_effects_compile = NULL,
                                     rebuild = NULL, model_prior_list = NULL,
                                     undeclared_parameterization = "noncentered",
                                     multiplier_data = NULL, fixed_only = FALSE){

  formula_input <- formula
  # the coding mode of the fixed-effect terms and random-coefficient blocks:
  # attr(formula, "coding"), or the fitted coding of the stored design that is
  # rebuilt (whose blocks are rebuilt with their stored codes)
  coding <- if(is.null(rebuild)) .bt_formula_coding_mode(formula_input) else rebuild$coding
  formula <- .bt_formula_random_formula(formula)
  if(!inherits(formula, "formula"))
    stop("'formula' must be a formula", call. = FALSE)
  resolved_random_terms <- if(inherits(formula_input, "BayesTools_random_effects")){
    formula_input$terms
  }else{
    attr(formula, "random_terms", exact = TRUE)
  }
  check_char(parameter, "parameter", allow_NA = FALSE)
  .bt_check_jags_node_name(parameter, "parameter")
  if(!is.data.frame(data))
    stop("'data' must be a data.frame")
  check_list(prior_list, "prior_list")
  selection <- .bt_fi_declarations(prior_list)
  if(length(selection)) prior_list[names(selection)] <- NULL
  .JAGS_formula_check_prior_list(prior_list)
  .bt_check_improper_formula_prior_list(prior_list, parameter, data, formula)
  .bt_check_prior_random(prior_random, allow_NULL = TRUE)
  prior_random <- .bt_prior_random_resolve(prior_random, undeclared_parameterization)
  .bt_check_random_effects_compile(random_effects_compile, allow_NULL = TRUE)
  .JAGS_check_init_range_inputs(prior_list, prior_random, parameter)
  # formula_scale can be TRUE/FALSE (apply to all continuous predictors) or a named list
  if(!is.null(formula_scale) && !is.logical(formula_scale) && !is.list(formula_scale)){
    stop("'formula_scale' must be NULL, TRUE, FALSE, or a named list.", call. = FALSE)
  }


  # remove the specified response
  formula <- .remove_response(formula)
  inline <- .bt_inline_formula(formula)
  if(length(inline$specs)){
    formula <- inline$formula
    inline$specs <- .bt_inline_bind(inline$specs, data, rebuild)
    data <- .bt_inline_data(data, inline$specs, names(inline$specs))
    prior_list <- .bt_inline_prior_names(prior_list)
    if(is.list(formula_scale)) names(formula_scale) <- .bt_inline_names(names(formula_scale))
    if(!is.null(prior_random)){
      for(i in seq_along(prior_random$blocks)){
        override <- prior_random$blocks[[i]]$terms
        if(!is.null(override)) names(prior_random$blocks[[i]]$terms) <- .bt_inline_names(names(override))
      }
    }
    if(length(resolved_random_terms)){
      for(i in seq_along(resolved_random_terms)){
        term <- resolved_random_terms[[i]]
        term$term_formula <- .bt_inline_formula(term$term_formula)$formula
        term$expr <- .bt_formula_rhs(term$term_formula)
        term$bar_call[[2L]] <- term$expr
        resolved_random_terms[[i]] <- term
      }
    }
  }
  formula <- .bt_formula_preserve_random_terms(formula, resolved_random_terms)
  .bt_validate_formula_replay_grammar(formula)
  # store log(intercept) attribute (for models relying on mu = log(intercept) + sum(beta_i * x_i) trick
  # exp(mu) = intercept * exp(sum(beta_i * x_i)) (e.g., Poisson regression / regression with log link etc...)
  log_intercept  <- isTRUE(attr(formula, "log(intercept)"))
  # store expressions (included later as the literal character input)
  expressions    <- .extract_expressions(formula)
  expression_specs <- .bt_validate_formula_expressions(
    expressions,
    data,
    allow_unresolved = TRUE
  )
  # store random effects (included later via a formula interface)
  parsed_random_effects <- .bt_formula_random_terms(formula)
  if(length(inline$specs)){
    for(block in parsed_random_effects){
      index <- intersect(all.vars(block$term_formula), names(inline$specs))
      if(length(index) && block$structure %in% c("cs", "hcs", "ar1", "har", "car")){
        .bt_inline_stop(.bt_inline_display(index[1L]), "Use literal data columns as a structured index.")
      }
    }
  }
  .bt_validate_random_effect_block_names(parsed_random_effects, prior_random)
  random_effects_compile <- .bt_resolve_random_effects_compile(
    random_effects = parsed_random_effects,
    random_effects_compile = random_effects_compile
  )
  # a rebuild keeps the stored compile mode of every block, checked before
  # any block (and the planner of the mean-centering default) is compiled
  if(!is.null(rebuild)){
    .bt_formula_rebuild_compile_modes_check(rebuild, random_effects_compile$mode)
  }
  random_effects_interface <- .bt_random_effects_interface(parsed_random_effects, prior_random)
  random_predictors_type <- .bt_random_effects_predictor_types(parsed_random_effects, data)
  # remove expressions and random effects from the formula
  formula <- .remove_expressions(formula)
  formula <- .remove_random_effects(formula)

  # handle -1 (no intercept) formulas: always add intercept back with spike(0) prior
  written_terms <- stats::terms(formula)
  no_intercept_specified <- attr(written_terms, "intercept") == 0
  if(no_intercept_specified){
    # remove -1 from formula and add intercept back
    formula <- formula_add_intercept(formula)
    # add a neutral point prior for the formula-scale intercept
    if(!"intercept" %in% names(prior_list)){
      prior_list[["intercept"]] <- prior(
        "spike",
        list(if(log_intercept) 1 else 0)
      )
    }
  }

  # obtain predictors characteristics factors
  formula_terms    <- stats::terms(formula)
  has_intercept    <- attr(formula_terms, "intercept") == 1
  predictors       <- as.character(attr(formula_terms, "variables"))[-1]
  if(any(!predictors %in% colnames(data)))
    stop(paste0("The ", paste0("'", predictors[!predictors %in% colnames(data)], "'", collapse = ", ")," predictor variable is missing in the data set."))
  if("intercept" %in% predictors){
    stop(
      "The predictor name 'intercept' is reserved for the formula intercept.",
      call. = FALSE
    )
  }
  matrix_predictors <- predictors[vapply(
    predictors,
    function(predictor){
      is.matrix(data[[predictor]]) && ncol(data[[predictor]]) > 1L && !predictor %in% names(inline$specs)
    },
    logical(1)
  )]
  if(length(matrix_predictors) > 0L){
    stop(
      "Matrix-valued predictor",
      if(length(matrix_predictors) > 1L) "s " else " ",
      paste0("'", matrix_predictors, "'", collapse = ", "),
      if(length(matrix_predictors) > 1L) " are" else " is",
      " not supported.",
      call. = FALSE
    )
  }
  predictors_type  <- sapply(predictors, function(predictor){
    if(is.factor(data[[predictor]]) | is.character(data[[predictor]])){
      return("factor")
    }else{
      return("continuous")
    }
  })
  if(length(predictors) == 0L){
    predictors_type <- stats::setNames(character(), character())
  }
  # the coding of each variable in each fixed-effect term: R's codes of the
  # written formula (level indicators for a factor whose lower-order term is
  # missing and for the first coded variable without an intercept; in the
  # legacy mode, of the formula with the intercept added), and the codes of
  # the formula with the intercept added (R's rule for lower-order terms only;
  # the rule of BayesTools 0.5.0 and earlier)
  structural_codes <- attr(formula_terms, "factors")
  if(is.matrix(structural_codes)){
    storage.mode(structural_codes) <- "integer"
  }
  if(!identical(dimnames(attr(written_terms, "factors")), dimnames(structural_codes))){
    stop("Internal error: the formula terms changed when its intercept was added.", call. = FALSE)
  }
  coded_variables <- .bt_formula_coded_variables(
    variables       = rownames(structural_codes),
    predictors_type = predictors_type,
    data            = data,
    formula_scale   = formula_scale
  )
  R_codes <- if(identical(coding, "legacy")){
    structural_codes
  }else{
    .bt_formula_R_codes(written_terms, coded_variables)
  }
  # logical predictors keep the outcome of BayesTools 0.5.0 in both codings:
  # a logical that R's codes of the formula (with the intercept added, as
  # 0.5.0 evaluated them; and of the written formula under R coding) code by
  # level indicators is refused
  .bt_validate_logical_factor_interactions(formula_terms, data, predictors_type, formula_scale,
                                           codes = structural_codes)
  .bt_validate_logical_indicator_coding(structural_codes, data, formula_scale,
                                        has_intercept = TRUE)
  if(identical(coding, "R")){
    .bt_validate_logical_indicator_coding(R_codes, data, formula_scale,
                                          has_intercept = !no_intercept_specified)
  }
  model_terms      <- c(if(has_intercept) "intercept", attr(formula_terms, "term.labels"))
  model_terms_type <- sapply(model_terms, function(model_term){
    model_term <- strsplit(model_term, ":")[[1]]
    if(length(model_term) == 1 && model_term == "intercept"){
      return("continuous")
    }else if(any(predictors_type[model_term] == "factor")){
      return("factor")
    }else{
      return("continuous")
    }
  })
  if(length(inline$specs)){
    for(term in model_terms){
      components <- strsplit(term, ":", fixed = TRUE)[[1L]]
      basis <- intersect(components, names(inline$specs))
      if(any(vapply(inline$specs[basis], function(x) x$degree > 1L, logical(1)))){
        if(identical(model_terms_type[[term]], "factor")){
          .bt_inline_stop(.bt_inline_display(term), "A polynomial basis cannot share a term with a factor.")
        }
        model_terms_type[[term]] <- "basis"
      }
    }
  }

  scale_predictors_type <- .bt_merge_predictor_types(predictors_type, random_predictors_type)
  .bt_validate_formula_scale(formula_scale, scale_predictors_type)

  if(length(parsed_random_effects) > 0){
    if(any(.get_grouping_factor(names(prior_list)) != "")){
      stop(
        "Random-effect priors must be supplied through 'prior_random'; 'prior_list' names containing '|' are no longer supported.",
        call. = FALSE
      )
    }
  }

  # R-squared budgets (the entries named by their budgets): their terms get
  # unbound R2 term priors before the defaults fill the remaining terms (see
  # R/priors-R2.R)
  prior_list <- .bt_g_assign_terms(prior_list, model_terms, model_terms_type, length(parsed_random_effects) > 0L)
  R2_entries <- .bt_R2_budget_entries(prior_list)
  R2_declarations <- prior_list[R2_entries]
  prior_list <- .bt_regularized_assign_terms(
    prior_list[!R2_entries], model_terms, model_terms_type, R2_declarations, parameter = parameter
  )
  R2_budgets <- .bt_R2_formula_budgets(R2_declarations, model_terms, prior_list,
                                       random_effects = length(parsed_random_effects) > 0L)
  R2_owner <- NULL
  R2_weights <- NULL
  scale_weights <- NULL
  if(!is.null(R2_budgets)){
    # Budget averages use relative weights. For predictor SDs keep the
    # original frequencies, including equal counts, before scaling any column.
    R2_weights <- .bt_R2_formula_weights(R2_budgets, data)
    weight_column <- .bt_R2_weights_name(R2_budgets[[1L]])
    if(!is.null(weight_column) && (is.null(rebuild) || isTRUE(rebuild$R2_frequency_scaling))){
      scale_weights <- as.numeric(data[[weight_column]])
    }
    if(length(parsed_random_effects) > 0L){
      # the budget that owns the random effects resolves its units and random
      # children before it binds its terms (R/priors-R2-random.R)
      R2_owner <- .bt_R2_random_owner(R2_budgets)
      R2_budgets[[R2_owner]]$random_tree <- .bt_R2_random_tree(
        budget         = R2_budgets[[R2_owner]],
        random_effects = parsed_random_effects,
        data           = data,
        prior_random   = prior_random,
        model_terms    = model_terms,
        prior_list     = prior_list
      )
    }
    if(log_intercept){
      .bt_R2_unavailable("R-squared budget priors are unavailable for formulas with a 'log(intercept)' attribute.")
    }
    # R coding of a formula without an intercept codes its first factor by
    # level cells, which absorb the intercept: the explained variance of the
    # budget is not defined
    if(identical(coding, "R") && no_intercept_specified){
      .bt_R2_unavailable(paste0(
        "R-squared budget priors are unavailable for formulas without an intercept ",
        "under R coding (attr(formula, \"coding\") <- \"R\"), whose level cells absorb ",
        "the intercept. Use declared coding (the default without the attribute), ",
        "which keeps the structural zero intercept and the contrasts of the factors."
      ))
    }
    prior_list <- .bt_R2_assign_terms(R2_budgets, prior_list, model_terms, model_terms_type)
  }

  # handle default priors: __default_factor and __default_continuous
  default_factor_prior     <- prior_list[["__default_factor"]]
  default_continuous_prior <- prior_list[["__default_continuous"]]
  has_defaults <- !is.null(default_factor_prior) || !is.null(default_continuous_prior)

  # remove default priors from prior_list before validation
  prior_list[["__default_factor"]]     <- NULL
  prior_list[["__default_continuous"]] <- NULL

  # fill in missing priors with defaults based on term type
  if(has_defaults){
    missing_terms <- model_terms[!model_terms %in% names(prior_list)]
    if(any(model_terms_type[missing_terms] %in% c("continuous", "basis")) && !is.null(default_continuous_prior)){
      default_continuous_prior <- .JAGS_formula_resolve_default_prior(
        default_prior = default_continuous_prior,
        default_name  = "__default_continuous"
      )
    }
    if(any(model_terms_type[missing_terms] == "factor") && !is.null(default_factor_prior)){
      default_factor_prior <- .JAGS_formula_resolve_default_prior(
        default_prior = default_factor_prior,
        default_name  = "__default_factor"
      )
    }

    for(term in model_terms){
      if(!term %in% names(prior_list)){
        term_type <- model_terms_type[[term]]
        if(term_type == "factor" && !is.null(default_factor_prior)){
          prior_list[[term]] <- default_factor_prior
        }else if(term_type %in% c("continuous", "basis") && !is.null(default_continuous_prior)){
          prior_list[[term]] <- default_continuous_prior
        }
      }
    }
    # a default that fills no term is discarded, and its 'init_range'
    .JAGS_check_init_range_unused_default(default_factor_prior, "__default_factor",
      any(model_terms_type[missing_terms] == "factor"), parameter)
    .JAGS_check_init_range_unused_default(default_continuous_prior, "__default_continuous",
      any(model_terms_type[missing_terms] %in% c("continuous", "basis")), parameter)
  }

  for(term in intersect(model_terms, names(prior_list))){
    prior_list[[term]] <- .JAGS_formula_canonicalize_none_prior(
      prior_list[[term]]
    )
  }
  if(length(selection)){
    prior_list <- .bt_fi_assign(prior_list, selection, model_terms, R2_budgets)
  }

  # check that all predictors have a prior distribution
  check_list(prior_list, "prior_list", check_names = model_terms, allow_other = FALSE, all_objects = TRUE)
  if(any(vapply(prior_list, function(p) is.prior.mixture(p) && is.prior.ordered(p), logical(1)))){
    .bt_ordered_stop(paste0(
      "JAGS formula binding is unavailable for mixtures of ordered prior containers. ",
      "Put mixture or spike-and-slab behavior on 'prior_ordered(total = )' instead."
    ), "BayesTools_ordered_unavailable")
  }

  if(log_intercept){
    .bt_validate_formula_log_intercept_prior(prior_list)
  }
  # a multiplier written as the text of a number is that number, in the model
  # text and for every reader of the compiled priors
  prior_list <- .bt_formula_multiplier_normalize_priors(prior_list, model_terms)
  .bt_validate_formula_term_priors(
    prior_list = prior_list,
    model_terms = model_terms,
    model_terms_type = model_terms_type
  )
  # R coding rejects contrast priors that R's codes apply to level indicators;
  # ordered priors keep the outcome of BayesTools 0.5.0 in both modes
  .bt_validate_indicator_coded_factor_priors(
    prior_list         = prior_list,
    model_terms        = model_terms,
    model_terms_type   = model_terms_type,
    predictors_type    = predictors_type,
    term_factors       = if(identical(coding, "declared")) structural_codes else R_codes,
    structural_factors = structural_codes,
    coding             = coding,
    ordered_only       = identical(coding, "declared")
  )

  formula_source_data <- data
  expression_data <- .bt_formula_expression_data(
    specs = expression_specs,
    formula_data = formula_source_data,
    n_rows = nrow(formula_source_data),
    context = paste0("Formula expression for parameter '", parameter, "'")
  )
  # the contrasts of the factors ('data') and the codes of the fitted design
  # that 'priors' declare: R's codes (legacy: of the formula with the
  # intercept added), or the declared codes (every variable by its contrast,
  # except the factors of a term whose prior declares independent coding)
  declared_codes <- function(resolved_data, priors){
    .bt_formula_declared_factor_codes(
      structural_codes = structural_codes,
      data             = resolved_data,
      predictors_type  = predictors_type,
      model_terms      = model_terms,
      model_terms_type = model_terms_type,
      prior_list       = priors
    )
  }
  resolve_coding <- function(priors){
    resolved_data <- .bt_apply_factor_prior_contrasts(
      data = formula_source_data,
      predictors_type = predictors_type,
      model_terms = model_terms,
      model_terms_type = model_terms_type,
      prior_list = priors,
      term_factors = R_codes,
      coding = coding
    )
    list(
      data  = resolved_data,
      codes = if(identical(coding, "declared")) declared_codes(resolved_data, priors) else R_codes
    )
  }
  # a point prior at zero on a factor term declares nothing here; it is then
  # bound to the codes its term has
  coding_priors <- prior_list
  resolved_coding <- resolve_coding(coding_priors)
  data <- resolved_coding$data
  factor_codes <- resolved_coding$codes
  prior_list <- .bt_formula_zero_factor_priors(
    prior_list       = prior_list,
    model_terms      = model_terms,
    model_terms_type = model_terms_type,
    predictors_type  = predictors_type,
    data             = data,
    factor_codes     = factor_codes,
    resolve          = resolve_coding,
    ordered_codes    = if(identical(coding, "declared")) structural_codes else R_codes
  )
  # a formula recompiled for a design saved by BayesTools 0.5.0 or earlier
  # with an explicit coding attribute: that coding must give the stored codes
  supplied_coding <- if(identical(coding, "legacy")) rebuild$supplied
  if(!is.null(supplied_coding) && is.matrix(structural_codes) && length(structural_codes) > 0L){
    supplied_codes <- if(identical(supplied_coding, "R")){
      .bt_formula_R_codes(written_terms, coded_variables)
    }else{
      declared_codes(data, coding_priors)
    }
    if(!identical(supplied_codes[coded_variables, , drop = FALSE],
                  structural_codes[coded_variables, , drop = FALSE])){
      .bt_formula_coding_mismatch_stop(
        paste0(
          rebuild$context, ": the formula has ",
          "attr(formula, \"coding\") = \"", supplied_coding, "\", which codes the ",
          "fixed-effect terms differently from the fitted formula for '",
          rebuild$parameter, "' (saved by BayesTools 0.5.0 or earlier)."
        ),
        parameter = rebuild$parameter
      )
    }
  }
  # the intercept is absent when the formula suppresses it and its prior, as
  # compiled (prior_none() is a point at zero), is the structural zero: a
  # point at the number 0 (1 for a log(intercept) formula); an
  # expression-valued point is not. The design of a formula recompiled for an
  # existing fit keeps the fitted record (absent in designs saved before it
  # was recorded)
  intercept_prior <- prior_list[["intercept"]]
  intercept_location <- if(is.prior.point(intercept_prior)) intercept_prior$parameters[["location"]]
  intercept_absent <- no_intercept_specified &&
    is.numeric(intercept_location) && length(intercept_location) == 1L &&
    isTRUE(intercept_location == if(log_intercept) 1 else 0)
  design_no_intercept <- if(is.null(rebuild)) intercept_absent else isTRUE(rebuild$no_intercept)
  # the cases of the declared-coding notice, signalled once per formula
  # together with those of its random-coefficient blocks (below)
  notice_cases <- list()
  if(identical(coding, "declared")){
    notice_cases <- .bt_formula_reference_zero_cases(
      model_terms       = model_terms,
      model_terms_type  = model_terms_type,
      written_terms     = written_terms,
      has_intercept     = !intercept_absent,
      is_zero           = function(model_term){
        prior <- prior_list[[model_term]]
        is.null(prior) || .bt_formula_prior_is_zero(prior)
      },
      codes             = factor_codes,
      data              = data,
      factor_predictors = names(predictors_type)[predictors_type == "factor"]
    )
  }
  scale_info <- list()

  # Reuse concrete fixed-factor contrasts in random-coefficient blocks unless
  # the block supplies its own contrast override. Values remain unscaled here;
  # only factor metadata changed above. The treatment fallback of a factor
  # whose fixed-effect terms all have a plain zero prior belongs to the fixed
  # design: the blocks read the factor with the contrasts it was supplied with,
  # as without those terms (.bt_factor_zero_terms_only(); a factor supplied
  # without contrasts takes treatment contrasts in the blocks too). The data
  # are also the stored source data, from which the formula is evaluated again.
  random_effect_unscaled_data <- data
  factor_predictors <- names(predictors_type)[predictors_type == "factor"]
  random_variables <- unique(unlist(lapply(parsed_random_effects, function(random_term){
    all.vars(random_term$term_formula)
  }), use.names = FALSE))
  for(factor_name in intersect(factor_predictors, random_variables)){
    supplied_contrasts <- attr(formula_source_data[[factor_name]], "contrasts", exact = TRUE)
    if(!is.null(supplied_contrasts) &&
       .bt_factor_zero_terms_only(factor_name, model_terms, model_terms_type,
                                  factor_predictors, coding_priors)){
      attr(random_effect_unscaled_data[[factor_name]], "contrasts") <- supplied_contrasts
    }
  }
  random_effect_scaled_data <- random_effect_unscaled_data

  # standardize continuous predictors if requested. This includes predictors
  # used only inside random-effect terms, excluding CAR time coordinates.
  if(!is.null(formula_scale) && any(scale_predictors_type == "continuous")){
    for(continuous in names(scale_predictors_type[scale_predictors_type == "continuous"])){
      if(!.bt_should_scale_predictor(formula_scale, continuous)){
        next
      }
      if(is.matrix(data[[continuous]]) && continuous %in% names(inline$specs)){
        values <- data[[continuous]]
        for(j in seq_len(ncol(values))){
          key <- paste0(continuous, j)
          x <- values[, j]
          info <- if(is.null(scale_weights)){
            list(mean = mean(x), sd = stats::sd(x))
          }else{
            .bt_R2_frequency_scale(x, scale_weights, .bt_inline_display(key), weight_column)
          }
          if(!is.finite(info$sd) || info$sd <= 0){
            .bt_inline_stop(.bt_inline_display(key), "Standardization requires a positive finite standard deviation.")
          }
          scale_info[[key]] <- info
          values[, j] <- (x - info$mean) / info$sd
        }
        data[[continuous]] <- random_effect_scaled_data[[continuous]] <- values
        next
      }
      # Columns are read as vectors: `data[, name]` stays a one-column tibble.
      scale_info[[continuous]] <- if(is.null(scale_weights)){
        list(mean = mean(data[[continuous]], na.rm = TRUE),
             sd   = stats::sd(data[[continuous]], na.rm = TRUE))
      }else{
        .bt_R2_frequency_scale(data[[continuous]], scale_weights, continuous, weight_column)
      }
      if(is.na(scale_info[[continuous]]$sd) || !is.finite(scale_info[[continuous]]$sd) || scale_info[[continuous]]$sd <= 0){
        scale_error <- paste0("Cannot standardize predictor '", continuous, "' because its standard deviation must be positive and finite.")
        if(any(vapply(prior_list, function(p){
          terms <- attr(p, "g_declaration", exact = TRUE)$terms
          length(terms) > 0L && continuous %in% unlist(strsplit(terms, ":", fixed = TRUE), use.names = FALSE)
        }, logical(1)))) .bt_g_stop(scale_error)
        # Frequency scaling and budget-owned random predictors use the budget's condition.
        if(!is.null(scale_weights) || (!is.null(R2_owner) && continuous %in% random_variables)){
          .bt_R2_stop(scale_error)
        }
        stop(scale_error, call. = FALSE)
      }
      data[[continuous]] <- (data[[continuous]] - scale_info[[continuous]]$mean) / scale_info[[continuous]]$sd
      random_effect_scaled_data[[continuous]] <- (
        random_effect_scaled_data[[continuous]] -
          scale_info[[continuous]]$mean
      ) / scale_info[[continuous]]$sd
    }
  }

  # get the default design matrix
  model_frame  <- tryCatch(
    stats::model.frame(formula, data = data, na.action = stats::na.pass),
    error = function(e){
      stop(conditionMessage(e), call. = FALSE)
    }
  )
  if(anyNA(model_frame)){
    stop("Formula predictors contain missing values.", call. = FALSE)
  }
  # a stored design is rebuilt with the contrasts it recorded for its logical
  # predictors
  model_matrix <- .bt_coded_model_matrix(model_frame, factor_codes, data = data,
                                         logical_contrasts = rebuild$logical_contrasts)
  .bt_validate_model_matrix_finite(model_matrix, "Formula")
  raw_column_names <- colnames(model_matrix)
  semantic_model_terms <- model_terms

  # check whether intercept is unique parameter
  if(sum(grepl("intercept", names(prior_list))) > 1)
    stop("only the intercept parameter can contain 'intercept' in its name.")
  # check whether any reserved term is in usage (note: __default_factor/__default_continuous are reserved but already removed from prior_list)
  .bt_validate_random_effect_reserved_name(
    colnames(data),
    context = "naming variables"
  )


  # replace interaction signs (due to JAGS incompatibility)
  colnames(model_matrix)  <- gsub(":", "__xXx__", colnames(model_matrix))
  column_names            <- colnames(model_matrix)
  names(prior_list)       <- gsub(":", "__xXx__", names(prior_list))
  names(model_terms_type) <- gsub(":", "__xXx__", names(model_terms_type))
  model_terms             <- gsub(":", "__xXx__", model_terms)

  # prepare the data based on the formula; the linear predictor syntax is
  # emitted from the registered 'linear_predictor' node of the fitted design
  # (see below)
  random_syntax  <- NULL
  JAGS_data      <- list()
  jags_data_names <- list()
  JAGS_data[[paste0("N_", parameter)]] <- nrow(data)
  JAGS_data <- .bt_formula_expression_merge_jags_data(
    JAGS_data,
    expression_data,
    context = paste0("Formula expression for parameter '", parameter, "'")
  )

  # prepare the indexing vector (the intercept column has index 0)
  if(has_intercept){
    terms_indexes    <- attr(model_matrix, "assign") + 1
    terms_indexes[1] <- 0
  }else{
    terms_indexes    <- attr(model_matrix, "assign")
  }

  # add remaining terms (omitting the intercept indexed as NA)
  for(i in unique(terms_indexes[terms_indexes > 0])){

    # extract the corresponding prior distribution for a given coefficient
    this_prior <- prior_list[[model_terms[i]]]

    # check whether the term is an interaction or not and save the corresponding attributes
    attr(this_prior, "interaction") <- grepl("__xXx__", model_terms[i])
    if(.is_prior_interaction(this_prior)){
      attr(this_prior, "interaction_terms") <- strsplit(model_terms[i], "__xXx__")[[1]]
    }


    if(model_terms_type[i] == "continuous"){

      # continuous variables or interactions of continuous variables are simple predictors
      term_columns <- which(terms_indexes == i)
      if(length(term_columns) != 1L){
        stop(
          "Continuous formula term '",
          gsub("__xXx__", ":", model_terms[i], fixed = TRUE),
          "' expands to ", length(term_columns),
          " design-matrix columns; matrix-valued continuous terms are not supported.",
          call. = FALSE
        )
      }
      data_name <- .bt_dnode_linear_predictor_data_name(parameter, model_terms[i])
      JAGS_data[[data_name]] <- model_matrix[, term_columns]
      jags_data_names[[model_terms[i]]] <- data_name

    }else if(model_terms_type[i] == "basis"){
      term_columns <- which(terms_indexes == i)
      this_prior <- .bt_inline_basis_prior(this_prior, length(term_columns), model_terms[i])
      data_name <- .bt_dnode_linear_predictor_data_name(parameter, model_terms[i])
      JAGS_data[[data_name]] <- model_matrix[, term_columns, drop = FALSE]
      jags_data_names[[model_terms[i]]] <- data_name
    }else if(model_terms_type[i] == "factor"){

      # factor variables or interactions with a factor requires factor style prior

      # add levels information attributes to factors
      if(is.prior.ordered(this_prior) && !.is_prior_interaction(this_prior)){
        attr(this_prior, "levels") <- length(levels(data[[model_terms[i]]]))
      }else if(is.prior.independent(this_prior)){
        attr(this_prior, "levels") <- sum(terms_indexes == i)
      }else{
        attr(this_prior, "levels") <- sum(terms_indexes == i) + 1
      }
      if(.is_prior_interaction(this_prior)){
        level_names <- list()
        for(sub_term in strsplit(model_terms[i], "__xXx__")[[1]]){
          if(predictors_type[sub_term] == "factor"){
            level_names[[sub_term]] <- levels(data[[sub_term]])
          }
        }
        attr(this_prior, "level_names") <- level_names
      }else{
        attr(this_prior, "level_names") <- levels(data[[model_terms[i]]])
      }
      attr(this_prior, "term_components") <- strsplit(model_terms[i], "__xXx__", fixed = TRUE)[[1]]
      attr(this_prior, "factor_terms") <- if(is.list(attr(this_prior, "level_names"))) {
        names(attr(this_prior, "level_names"))
      } else {
        model_terms[i]
      }
      # A factor that this term codes by level indicators (code 2 of the
      # fitted design: `g` in the `g:x` term of `~ g + g:x` under R coding,
      # or a term whose prior declares independent coding) has the
      # independent (identity) coding in the term, whatever the contrast of
      # its other terms, so its coordinates are level cells. Ordered priors
      # keep the data contrast, which their own design check needs to reject
      # such a term.
      term_factor_codes <- factor_codes[, gsub("__xXx__", ":", model_terms[i], fixed = TRUE), drop = FALSE]
      attr(this_prior, "factor_contrasts") <- vapply(attr(this_prior, "factor_terms"), function(factor_term) {
        factor_contrast <- attr(data[[factor_term]], "contrasts")
        if(!is.prior.ordered(this_prior) && term_factor_codes[factor_term, 1L] == 2){
          "contr.independent"
        }else if(is.null(factor_contrast)){
          "contr.treatment"
        }else if(is.character(factor_contrast)){
          factor_contrast[1]
        }else{
          stop("Unsupported matrix-valued factor contrast metadata.", call. = FALSE)
        }
      }, character(1))
      if(.is_prior_interaction(this_prior) && .bt_regularized_interaction(this_prior)){
        actual <- attr(this_prior, "factor_contrasts", exact = TRUE)
        indicators <- names(actual)[term_factor_codes[names(actual), 1L] == 2L]
        this_prior <- .bt_regularized_resolve_factor(this_prior, gsub("__xXx__", ":", model_terms[i],
                                                                    fixed = TRUE), actual, indicators)
        attr(this_prior, "levels") <- sum(terms_indexes == i) + as.integer(!is.prior.independent(this_prior))
      }
      # a factor coded by a mean-difference or orthonormal contrast in an
      # interaction needs a prior that does not depend on the coding basis
      .bt_validate_basis_invariant_factor_prior(
        prior            = this_prior,
        model_term       = model_terms[i],
        factor_contrasts = attr(this_prior, "factor_contrasts"),
        level_names      = attr(this_prior, "level_names")
      )
      factor_design_info <- .factor_term_design_from_formula(
        formula         = formula,
        data            = data,
        predictors      = predictors,
        predictors_type = predictors_type,
        term_index      = i,
        term_components = attr(this_prior, "term_components"),
        factor_terms    = attr(this_prior, "factor_terms"),
        has_intercept   = has_intercept,
        factor_codes    = factor_codes
      )
      attr(this_prior, "factor_design")     <- factor_design_info[["design"]]
      attr(this_prior, "factor_cell_names") <- factor_design_info[["cell_names"]]
      if(is.prior.ordered(this_prior)){
        this_prior <- .bt_bind_ordered_prior_metadata(this_prior, paste0(parameter, "_", model_terms[i]))
      }

      data_name <- .bt_dnode_linear_predictor_data_name(parameter, model_terms[i])
      JAGS_data[[data_name]] <- model_matrix[,terms_indexes == i, drop = FALSE]
      jags_data_names[[model_terms[i]]] <- data_name

    }else{
      stop("Unrecognized model term.")
    }

    # update the corresponding prior distribution back into the prior list
    # (and forward attributes to lower level components in the case of spike and slab and mixture priors)
    if(is.prior.spike_and_slab(this_prior) || is.prior.mixture(this_prior)){
      for(p in seq_along(this_prior)){
        attr(this_prior, "levels")            -> attr(this_prior[[p]], "levels")
        attr(this_prior, "level_names")       -> attr(this_prior[[p]], "level_names")
        attr(this_prior, "interaction", exact = TRUE)       -> attr(this_prior[[p]], "interaction")
        attr(this_prior, "interaction_terms") -> attr(this_prior[[p]], "interaction_terms")
        attr(this_prior, "term_components")   -> attr(this_prior[[p]], "term_components")
        attr(this_prior, "factor_terms")      -> attr(this_prior[[p]], "factor_terms")
        attr(this_prior, "factor_contrasts")  -> attr(this_prior[[p]], "factor_contrasts")
        attr(this_prior, "factor_design")     -> attr(this_prior[[p]], "factor_design")
        attr(this_prior, "factor_cell_names") -> attr(this_prior[[p]], "factor_cell_names")
        attr(this_prior, "coefficient_dim")   -> attr(this_prior[[p]], "coefficient_dim")
        attr(this_prior, "ordered_metadata")  -> attr(this_prior[[p]], "ordered_metadata")
      }
      this_prior -> prior_list[[model_terms[i]]]
    }else{
      this_prior -> prior_list[[model_terms[i]]]
    }

  }

  prior_list <- .bt_regularized_bind_terms(prior_list, parameter)
  g_binding <- .bt_g_binding(prior_list, parameter, model_matrix, terms_indexes, model_terms, JAGS_data)
  prior_list <- g_binding$priors
  JAGS_data <- g_binding$data
  joint <- FALSE
  if(length(selection) || length(R2_budgets)){
    context <- .bt_R2_dilution_multiplier_context(
      prior_list = c(model_prior_list, stats::setNames(Filter(is.prior, prior_list),
                                                       paste0(parameter, "_", names(Filter(is.prior, prior_list))))),
      data = multiplier_data, rebuild = rebuild, parameter = parameter)
    plan <- .bt_fi_plan(prior_list, selection, parameter, model_terms, R2_budgets, context)
    joint <- plan$joint
    R2_budgets <- plan$budgets
  }
  # bind the R-squared budgets to the design: coefficient maps, Beta shapes,
  # and the total and allocation priors of each budget
  R2_random_split <- NULL
  if(!is.null(R2_budgets)){
    prior_list <- .bt_R2_bind_formula(
      prior_list    = prior_list,
      budgets       = R2_budgets,
      parameter     = parameter,
      model_matrix  = model_matrix,
      terms_indexes = terms_indexes,
      model_terms   = model_terms,
      formula       = formula,
      data          = data,
      coding        = coding,
      factor_codes  = factor_codes,
      weights       = R2_weights,
      # the laws of the character multipliers of a formula with a diluted
      # budget: the priors of the fit and of this formula's terms, and the
      # model data (unknown to JAGS_formula() alone); a rebuild replays the
      # fitted laws
      multiplier_context = context
    )
    R2_random_split <- attr(prior_list, "R2_random_split", exact = TRUE)
    attr(prior_list, "R2_random_split") <- NULL
    # the constants of diluted budgets reach JAGS as
    # formula data, like the design columns
    JAGS_data <- .bt_R2_dilution_jags_data(JAGS_data, prior_list, parameter)
  }
  if(joint){
    prior_list <- .bt_fi_bind(prior_list, selection, R2_budgets, parameter, model_terms, terms_indexes,
                              model_matrix, R2_weights, context, plan$omega)
    constants <- .bt_fi_constants(prior_list)
    clashes <- intersect(names(constants), c(names(JAGS_data), paste0(parameter, "_", names(prior_list))))
    if(length(clashes)) .bt_fi_stop("The formula already uses inclusion node '", clashes[[1L]], "'.")
    JAGS_data <- c(JAGS_data, constants)
  }
  if(fixed_only){
    fixed_priors <- Filter(is.prior, prior_list)
    return(stats::setNames(fixed_priors, paste0(parameter, "_", names(fixed_priors))))
  }

  # compile the random effects
  random_scale_terms <- character()
  random_sd_leaves <- list()
  external_sd_blocks <- FALSE
  random_correlation_required <- character()
  add_parameters <- character()
  jags_modules <- character()
  required_packages <- character()
  random_sd_binding_context <- .bt_random_sd_binding_context(
    random_effects = parsed_random_effects,
    prior_random = prior_random,
    parameter = parameter
  )
  # the blocks whose SDs an R-squared budget owns
  random_sd_binding_context <- .bt_R2_random_binding_context(random_sd_binding_context, R2_random_split)
  # the multipliers of the allocations (accepted on a total SD, refused on
  # weights and gates) are checked unless a design saved without them is
  # rebuilt (.bt_check_random_allocation_multiply_by(); the blocks are
  # checked when they are compiled)
  if(.bt_formula_rebuild_applies_random_multipliers(rebuild) && length(parsed_random_effects) > 0L){
    .bt_check_random_allocation_multiply_by(prior_random)
  }
  if(length(random_sd_binding_context$prior_list) > 0L){
    prior_list <- c(prior_list, random_sd_binding_context$prior_list)
  }
  if(length(random_sd_binding_context$syntax) > 0L){
    random_syntax <- c(random_syntax, random_sd_binding_context$syntax)
  }
  if(length(random_sd_binding_context$add_parameters) > 0L){
    add_parameters <- c(add_parameters, random_sd_binding_context$add_parameters)
  }
  compiled_random_effects <- parsed_random_effects
  mean_centering <- list()
  # the blocks also read the compiled priors of this formula's terms under
  # their node names ("<parameter>_<term>"), which own the SD multipliers that
  # name them (.bt_random_effect_sd_multiplier_support())
  own_priors <- Filter(is.prior, prior_list)
  if(length(own_priors) > 0L){
    names(own_priors) <- paste0(parameter, "_", names(own_priors))
    model_prior_list <- c(model_prior_list, own_priors)
  }
  compile_random_block <- function(random_i, mean_centering_fallback = NULL, mean_centering_serves = NULL){
    random_effect_data <- random_effect_scaled_data
    random_structure <- .bt_random_effect_structure(parsed_random_effects[[random_i]])
    if(random_structure %in% c("cs", "hcs", "ar1", "car", "har")){
      random_effect_data <- random_effect_unscaled_data
    }
    compile_mode <- .bt_random_effects_compile_mode(
      random_effects_compile,
      parsed_random_effects[[random_i]]$block_name
    )
    .JAGS_random_effect_formula(
      parsed_random_effects[[random_i]],
      parameter,
      random_effect_data,
      prior_random = prior_random,
      sd_binding_context = random_sd_binding_context,
      group_data = random_effect_unscaled_data,
      compile_mode = compile_mode,
      coding = coding,
      fitted_codes = rebuild$random_factor_codes[[parsed_random_effects[[random_i]]$block_name]],
      logical_contrasts = rebuild$random_logical_contrasts[[
        parsed_random_effects[[random_i]]$block_name]],
      rebuild = rebuild,
      mean_centering_fallback = mean_centering_fallback,
      mean_centering_serves = mean_centering_serves,
      model_prior_list = model_prior_list
    )
  }
  # the warnings of each block's first compilation (shown), which its
  # recompilation does not repeat
  first_warnings <- vector("list", length(parsed_random_effects))
  compiled_random_blocks <- lapply(seq_along(parsed_random_effects), function(random_i){
    withCallingHandlers(compile_random_block(random_i), warning = function(condition){
      first_warnings[[random_i]] <<- c(first_warnings[[random_i]], conditionMessage(condition))
    })
  })
  # the top-level mean-centering default of prior_random() compiles the
  # blocks that cannot be mean-centered noncentered
  # (.bt_random_effect_mean_fallbacks()); a warning that the first
  # compilation of the block raised is not raised again, any other is
  compile_again <- function(random_i, ...){
    withCallingHandlers(compile_random_block(random_i, ...), warning = function(condition){
      if(conditionMessage(condition) %in% first_warnings[[random_i]]){
        invokeRestart("muffleWarning")
      }
    })
  }
  blocks_with <- function(has) which(vapply(compiled_random_blocks, has, logical(1)))
  mean_fixed_design <- function(){
    .bt_random_effect_mean_fixed_design(
      parameter = parameter, model_matrix = model_matrix, terms_indexes = terms_indexes,
      model_terms = model_terms, model_terms_type = model_terms_type, prior_list = prior_list,
      has_intercept = has_intercept, log_intercept = log_intercept
    )
  }
  plan_mean_blocks <- function(fixed){
    mean_blocks <- blocks_with(function(temp_random) !is.null(temp_random[["mean_centering"]]))
    plan <- .bt_random_effect_mean_fallbacks(
      blocks = lapply(mean_blocks, function(random_i){
        list(term = compiled_random_blocks[[random_i]][["random_effect"]],
             centering = compiled_random_blocks[[random_i]][["mean_centering"]])
      }),
      fixed = fixed
    )
    c(plan, list(mean_blocks = mean_blocks, fixed = fixed))
  }
  plan <- NULL
  default_mean_blocks <- blocks_with(function(temp_random) isTRUE(temp_random[["mean_centering"]]$default))
  structured_default <- blocks_with(function(temp_random) isTRUE(temp_random[["structured_default"]]))
  if(length(c(default_mean_blocks, structured_default)) > 0L &&
     length(blocks_with(function(temp_random) !is.null(temp_random[["mean_centering"]]))) > 0L){
    plan <- plan_mean_blocks(mean_fixed_design())
    # the structured default yields to explicit requests: when the plan
    # refuses one for having nothing to absorb and no parent, the formula is
    # planned once more with the structured blocks under the default compiled
    # as ordinary default blocks, and that plan is kept when it refuses no
    # explicit request (an error in it is a refusal); a structured block it
    # leaves out keeps the structured default, and the warnings of the
    # recompilations are raised only for the blocks the kept plan uses
    if(identical(plan$refusal$kind, "absorb") && length(structured_default) > 0L){
      first_blocks <- compiled_random_blocks
      deferred <- vector("list", length(parsed_random_effects))
      second <- tryCatch({
        for(random_i in structured_default){
          compiled_random_blocks[[random_i]] <- withCallingHandlers(
            compile_again(random_i, mean_centering_serves = plan$refusal$block_name),
            warning = function(condition){
              deferred[[random_i]] <<- c(deferred[[random_i]], list(condition))
              invokeRestart("muffleWarning")
            })
        }
        plan_mean_blocks(plan$fixed)
      }, error = function(condition) NULL)
      if(!is.null(second) && is.null(second$refusal)){
        left_out <- second$mean_blocks[as.integer(names(second$fallbacks))] %in% structured_default
        restored <- second$mean_blocks[as.integer(names(second$fallbacks))[left_out]]
        compiled_random_blocks[restored] <- first_blocks[restored]
        second$fallbacks <- second$fallbacks[!left_out]
        # a structured block that is the mean-centered parent of the refused
        # block (or of that parent, ...) yields to its request; the others
        # follow the default
        kept_names <- vapply(second$specs, `[[`, character(1), "block_name")
        needed <- character()
        parent <- second$specs[[match(plan$refusal$block_name, kept_names)]]$parent
        while(!is.null(parent)){
          needed <- c(needed, parent$block)
          parent <- second$specs[[match(parent$block, kept_names)]]$parent
        }
        for(random_i in setdiff(structured_default, restored)){
          for(condition in deferred[[random_i]]) warning(condition)
          if(!compiled_random_blocks[[random_i]]$random_effect$block_name %in% needed){
            compiled_random_blocks[[random_i]]$random_effect$parameterization_reason <-
              .bt_random_effect_mean_default_structure_follows_reason(plan$refusal$block_name)
          }
        }
        plan <- second
      }
    }
    if(!is.null(plan$refusal)){
      stop(plan$refusal$refusal, call. = FALSE)
    }
    for(j in as.integer(names(plan$fallbacks))){
      random_i <- plan$mean_blocks[[j]]
      compiled_random_blocks[[random_i]] <- compile_again(
        random_i, mean_centering_fallback = plan$fallbacks[[as.character(j)]])
    }
  }
  # a rebuild for existing draws keeps their latent layouts in the final
  # compilation of each block
  if(!is.null(rebuild)){
    for(temp_random in compiled_random_blocks){
      .bt_random_effect_rebuild_layout_check(temp_random[["random_effect"]], rebuild)
    }
  }
  for(random_i in seq_along(parsed_random_effects)){
    random_structure <- .bt_random_effect_structure(parsed_random_effects[[random_i]])
    temp_random <- compiled_random_blocks[[random_i]]
    notice_cases <- c(notice_cases, temp_random[["notice_cases"]])
    compiled_random_effects[[random_i]] <- temp_random[["random_effect"]]
    if(!is.null(temp_random[["mean_centering"]])){
      mean_centering[[as.character(random_i)]] <- temp_random[["mean_centering"]]
    }

    for(data_i in seq_along(temp_random[["data"]])){
      JAGS_data[[names(temp_random[["data"]])[data_i]]] <- temp_random[["data"]][[data_i]]
    }
    random_key <- paste0("__xREx__", attr(compiled_random_effects[[random_i]], "random_block"))
    jags_data_names[random_key] <- list(compiled_random_effects[[random_i]]$jags_data_names)
    random_sd_leaves[[random_key]] <- .bt_random_effect_scale_sd_leaves(temp_random[["random_effect"]])
    # a block with an external SD source has no SD scale terms, but its
    # original-scale correlations need the structure
    external_sd_blocks <- external_sd_blocks ||
      .bt_random_effect_external_sd_block(temp_random[["random_effect"]])
    if(random_structure %in% c("us", "cs", "hcs", "ar1", "car", "har") &&
       is.numeric(compiled_random_effects[[random_i]]$n_columns) &&
       length(compiled_random_effects[[random_i]]$n_columns) == 1L &&
       !is.na(compiled_random_effects[[random_i]]$n_columns) &&
       compiled_random_effects[[random_i]]$n_columns > 1L){
      random_correlation_required <- c(random_correlation_required, random_key)
    }

    random_syntax  <- c(random_syntax,  temp_random[["random_syntax"]])
    prior_list     <- c(prior_list, temp_random[["prior_list"]])
    random_scale_terms <- c(random_scale_terms, temp_random[["random_scale_terms"]])
    add_parameters <- c(add_parameters, temp_random[["add_parameters"]])
    jags_modules <- c(jags_modules, temp_random[["jags_modules"]])
    required_packages <- c(required_packages, temp_random[["required_packages"]])
  }

  # mean-centered blocks sample their group effects around the fixed terms
  # (and parent block) they absorb (JAGS-formula-random-mean.R)
  if(length(mean_centering) > 0L){
    mean_blocks <- as.integer(names(mean_centering))
    blocks <- lapply(mean_blocks, function(random_i){
      list(term = compiled_random_effects[[random_i]], centering = mean_centering[[as.character(random_i)]])
    })
    # the plan already resolved the translations of the blocks it kept
    translations <- if(!is.null(plan) && identical(plan$mean_blocks[plan$kept], mean_blocks)){
      .bt_random_effect_mean_translations(blocks, fixed = plan$fixed, specs = plan$specs)
    }else{
      .bt_random_effect_mean_translations(blocks, fixed = mean_fixed_design())
    }
    for(j in seq_along(mean_blocks)){
      random_i <- mean_blocks[[j]]
      compiled_random_effects[[random_i]]$mean_translation <- translations[[j]]$spec
      random_syntax <- c(random_syntax, translations[[j]]$syntax)
      for(data_name in names(translations[[j]]$data)){
        JAGS_data[[data_name]] <- translations[[j]]$data[[data_name]]
      }
      compiled_random_effects[[random_i]]["jags_data_names"] <- list(c(
        compiled_random_effects[[random_i]]$jags_data_names, names(translations[[j]]$data)
      ))
      random_key <- paste0("__xREx__", attr(compiled_random_effects[[random_i]], "random_block"))
      jags_data_names[random_key] <- list(compiled_random_effects[[random_i]]$jags_data_names)
      # a linked parent's rows enter through its child's locations, and the
      # absorbed terms' columns through the group locations
      if(!is.null(translations[[j]]$spec$child)){
        row_data <- paste0(compiled_random_effects[[random_i]]$parameter_stem, c("_xRE_MAPx", "_xRE_DATAx", "_xRE_COLx"))
        JAGS_data[row_data] <- NULL
        compiled_random_effects[[random_i]]["jags_data_names"] <- list(setdiff(
          compiled_random_effects[[random_i]]$jags_data_names, row_data
        ))
        jags_data_names[random_key] <- list(compiled_random_effects[[random_i]]$jags_data_names)
      }
      for(model_term in translations[[j]]$spec$absorbed_terms){
        if(!is.null(jags_data_names[[model_term]])){
          JAGS_data[[jags_data_names[[model_term]]]] <- NULL
          jags_data_names[[model_term]] <- NULL
        }
      }
    }
  }

  # add the parameter name as a prefix and attribute to each prior in the list
  names(prior_list) <- paste0(parameter, "_", names(prior_list))
  for(i in seq_along(prior_list)){
    attr(prior_list[[i]], "parameter") <- parameter
  }
  .bt_validate_ordered_shared_allocations(prior_list)
  .bt_regularized_validate_roots(prior_list)
  if(.JAGS_prior_list_uses_BayesTools_module(prior_list)){
    jags_modules <- c(jags_modules, "BayesTools")
    required_packages <- c(required_packages, "BayesTools")
  }

  # one declared-coding notice for the fixed-effect terms and random blocks
  notice <- .bt_formula_reference_zero_notice(parameter, notice_cases)
  if(!is.null(notice)){
    message(notice)
  }

  # preserve log(intercept) and coding attributes on output formula
  if(log_intercept){
    attr(formula, "log(intercept)") <- TRUE
  }
  attr(formula, "coding") <- if(identical(coding, "R")) "R"

  output <- list(
    formula_syntax = NULL, # emitted from the fitted design below
    data           = JAGS_data,
    prior_list     = prior_list,
    formula        = formula,
    add_parameters = unique(add_parameters),
    jags_modules   = unique(jags_modules),
    required_packages = unique(required_packages)
  )

  # add scale information if standardization was applied
  if(exists("scale_info") && length(scale_info) > 0){
    # a homogeneous-SD random block with a scaled column has no original-scale
    # SDs and would only fail after sampling: refuse it before any fitting
    for(random_term in compiled_random_effects){
      if(length(.bt_parameter_coordinates_random_sd_names(random_term)) > 0L &&
         .random_sd_homogeneous_scaled_block(random_term$sd_leaves, names(scale_info))){
        .random_sd_homogeneous_scaled_stop(
          random_term$sd_leaves$leaf_names, parameter = parameter
        )
      }
    }
    # add parameter prefix to scale_info names for consistency
    names(scale_info) <- paste0(parameter, "_", names(scale_info))
    # store the parameter, the log_intercept flag (for the unscaling
    # transformation), the point terms and the random-effect SD structure
    scale_info <- .bt_formula_scale_attach_structure(
      scale_info,
      parameter = parameter,
      log_intercept = log_intercept,
      point_terms = .formula_scale_point_terms(
        prior_list = prior_list,
        parameter = parameter,
        model_terms = model_terms
      ),
      random_sd_leaves = if(length(random_scale_terms) > 0 || external_sd_blocks) random_sd_leaves,
      random_correlation_required = random_correlation_required
    )
    output$formula_scale <- scale_info
  }

  design_formula <- formula
  attr(design_formula, "log(intercept)") <- NULL
  attr(design_formula, "coding") <- NULL

  fixed_jags_names <- paste0(parameter, "_", model_terms)
  fixed_name_map <- .bt_formula_name_map(
    jags_name = fixed_jags_names,
    kind = rep("fixed", length(fixed_jags_names)),
    formula_parameter = rep(parameter, length(fixed_jags_names)),
    term = .bt_inline_display(semantic_model_terms),
    role = rep("coefficient", length(fixed_jags_names))
  )
  generated_names <- unique(.bt_parameter_coordinates_base(
    c(names(prior_list), JAGS_to_monitor(prior_list), add_parameters)
  ))
  generated_names <- generated_names[nzchar(generated_names)]
  random_names <- setdiff(generated_names, fixed_jags_names)
  random_name_map <- .bt_formula_name_map_empty()
  if(length(random_names) > 0L){
    R2_nodes <- .bt_R2_declared_nodes(prior_list)
    R2_bases <- .bt_parameter_coordinates_base(R2_nodes$coordinate)
    random_terms <- rep("", length(random_names))
    random_roles <- random_names
    random_kinds <- rep("generated", length(random_names))
    for(i in seq_along(random_names)){
      r2_source <- match(random_names[i], R2_bases)
      if(!is.na(r2_source)){
        random_roles[i] <- paste0("r2_", R2_nodes$role[r2_source])
        random_terms[i] <- R2_nodes$term[r2_source]
        next
      }
      matches <- vapply(compiled_random_effects, function(random_term){
        is.character(random_term$parameter_stem) &&
          length(random_term$parameter_stem) == 1L &&
          startsWith(random_names[i], paste0(random_term$parameter_stem, "_"))
      }, logical(1))
      if(any(matches)){
        matching_terms <- compiled_random_effects[matches]
        stem_lengths <- vapply(matching_terms, function(random_term){
          nchar(random_term$parameter_stem)
        }, integer(1))
        random_term <- matching_terms[[which.max(stem_lengths)]]
        random_kinds[i] <- "random"
        random_terms[i] <- random_term$block_name
        random_roles[i] <- substring(
          random_names[i],
          nchar(random_term$parameter_stem) + 1L
        )
      }else{
        fixed_matches <- which(vapply(fixed_jags_names, function(fixed_name){
          startsWith(random_names[i], paste0(fixed_name, "_"))
        }, logical(1)))
        if(length(fixed_matches) > 0L){
          fixed_match <- fixed_matches[which.max(nchar(
            fixed_jags_names[fixed_matches]
          ))]
          random_kinds[i] <- "fixed_auxiliary"
          random_terms[i] <- semantic_model_terms[fixed_match]
          random_roles[i] <- substring(
            random_names[i],
            nchar(fixed_jags_names[fixed_match]) + 1L
          )
        }
      }
    }
    random_name_map <- .bt_formula_name_map(
      jags_name = random_names,
      kind = random_kinds,
      formula_parameter = rep(parameter, length(random_names)),
      term = random_terms,
      role = random_roles
    )
  }
  formula_output_map <- .bt_formula_name_map(
    jags_name = parameter,
    kind = "formula_output",
    formula_parameter = parameter,
    term = "",
    role = "linear_predictor"
  )
  name_map <- rbind(fixed_name_map, random_name_map, formula_output_map)
  class(name_map) <- c("BayesTools_formula_name_map", "data.frame")
  attr(name_map, "schema_version") <- .bt_formula_name_map_version
  .bt_validate_formula_name_map(name_map)

  output$formula_design <- .JAGS_formula_design_object(
    parameter         = parameter,
    formula           = design_formula,
    log_intercept     = log_intercept,
    model_frame       = model_frame,
    source_data       = random_effect_unscaled_data,
    model_matrix      = model_matrix,
    raw_column_names  = raw_column_names,
    column_names      = column_names,
    predictors        = predictors,
    predictors_type   = predictors_type,
    model_terms       = model_terms,
    model_terms_type  = model_terms_type,
    prior_list        = prior_list,
    formula_scale     = output$formula_scale,
    expressions       = expressions,
    expression_specs  = expression_specs,
    expression_data   = expression_data,
    random_effects    = compiled_random_effects,
    random_effects_compile = random_effects_compile,
    jags_data_names   = jags_data_names,
    name_map          = name_map,
    random_allocations = random_sd_binding_context$allocations,
    random_effects_interface = random_effects_interface,
    # a design rebuilt for one saved by BayesTools 0.5.0 or earlier stores
    # no mode or codes, as the saved design
    coding            = if(!identical(coding, "legacy")) coding,
    factor_codes      = if(!identical(coding, "legacy")) factor_codes,
    no_intercept      = design_no_intercept
  )
  if(length(inline$specs)){
    output$formula_design$inline_predictors <- inline$specs
    for(key in names(inline$specs)){
      output$formula_design$source_data[[key]] <- NULL
      # Keep the polynomial recurrence with the fitted model frame as
      # stats::poly() does, so replay can check its basis without new rows.
      if(!is.null(inline$specs[[key]]$coefs)){
        attr(output$formula_design$model_frame[[key]], "coefs") <- inline$specs[[key]]$coefs
      }
    }
  }
  if(!is.null(scale_weights)){
    output$formula_design$R2_frequency_scaling <- TRUE
  }
  # The formula syntax is the registered 'linear_predictor' node of the fitted
  # design, followed by the random-effect syntax. It ends with a complete line:
  # JAGS_fit() appends the next formula's syntax directly after it, and the SD
  # assignments that end the syntax of a marginalized block have no newline.
  output$formula_syntax <- paste0(
    .bt_deterministic_node_emit(.bt_dnode_linear_predictor(output$formula_design)),
    .bt_fi_record(output$prior_list)$tilt,
    paste0(random_syntax, collapse = "\n"),
    collapse = "\n"
  )
  if(!endsWith(output$formula_syntax, "\n")){
    output$formula_syntax <- paste0(output$formula_syntax, "\n")
  }
  # Carry the fitted fixed-effect design with the formula-scale metadata so
  # that every consumer derives original-scale coefficients from the design.
  output$formula_scale <- .bt_formula_scale_with_unscale_design(
    output$formula_scale,
    output$formula_design
  )
  output$formula_design$formula_scale <- output$formula_scale
  output$random_effects_interface <- random_effects_interface
  # the external total of a budget is no term or node of this formula
  # (R/priors-R2-source.R)
  if(!is.null(R2_budgets)){
    .bt_R2_source_check_formula(R2_budgets, output, parameter)
  }

  return(output)
}
