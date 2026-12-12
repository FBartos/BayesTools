# R-squared variance-budget priors for formula terms.
#
# A budget declared by prior_R2() is an entry of a formula prior list whose
# name is not a formula term; the name of the entry names the budget.
# JAGS_formula() binds it to the terms of the formula: the total R-squared r ~
# Beta(a_M, b_M) and the allocation phi ~ Dirichlet(alpha_M) over the
# retained allocation units become ordinary priors of the formula (named after
# the budget), and every retained term becomes an R2 term container whose
# coefficients are deterministic functions of W = r / (1 - r), its
# allocation, and its own direction coordinates prior_par_z_<coefficient>. The
# residual scale enters through the 'multiply_by' attribute of the term, so
# coefficients are in residual-SD units. A budget whose total is an SD
# parameter of the model allocates its square instead (R/priors-R2-source.R).
# See ?prior_R2 for the coefficient laws and cross-model conventions.

.bt_R2_laws             <- c("exact", "normal", "laplace")
.bt_R2_conventions      <- c("common", "linked", "conditioning")
.bt_R2_concentrations   <- c("inherited", "fixed_total")
.bt_R2_contrasts        <- c("orthonormal", "meandif", "treatment")
.bt_R2_gate_actions     <- c("remove", "redistribute")

#' @title R-squared variance-budget prior for formula terms
#'
#' @description Declares a joint prior distribution for the coefficients of
#' several formula terms through a budget for the explained variance. The
#' total R-squared of the terms has the Beta prior \code{total}, its
#' signal-to-noise ratio \eqn{W = r / (1 - r)} is allocated to the terms by
#' the Dirichlet prior \code{allocation}, and each term turns its share into
#' coefficients by the selected coefficient law. Place the object in a formula
#' prior list under a name that is not a formula term, which names the budget
#' (e.g., \code{R2 = prior_R2(...)}); see Details.
#'
#' @param terms character vector of the formula term labels of the budget in
#' the full candidate model (e.g., \code{c("x", "f", "x:f")}; \code{"x:f"} and
#' \code{"f:x"} name the same term), or \code{NULL} (default) for every
#' fixed-effect term of the formula that has no prior of its own and that no
#' other budget names (at most one budget of a formula; a term with a point
#' prior at zero stays in it, excluded from the model). A term of the budget
#' that a model's formula does not contain (or excludes by a point prior at
#' zero) follows \code{gate_action}: under \code{"remove"} its share is drawn
#' and not used, so that the retained terms keep their prior of the full
#' candidate model; under \code{"redistribute"} it is deleted, and the
#' retained terms share the whole budget.
#' @param total Beta prior on the total R-squared of the full candidate model,
#' \code{prior("beta", list(alpha = a, beta = b))} (default Beta(1, 1)), or a
#' spike-and-slab prior with that Beta slab,
#' \code{prior_spike_and_slab(prior("beta", ...), prior_inclusion = ...)},
#' whose spike is zero signal in the budget (the budget null) and whose
#' inclusion prior is a probability prior (\code{prior("spike", list(p))} or a
#' Beta prior). Other mixtures are not supported. Or an SD parameter of the
#' model, \code{parameter_source("tau")}, whose square is the variance that
#' the budget allocates in place of an R-squared, with or without
#' \code{random}; see the end of the section on random effects. The attribute
#' \code{init_range} on the Beta prior (on the slab of a spike-and-slab
#' total), \code{attr(total, "init_range") <- c(lower, upper)}, restricts
#' where each chain starts the budget's total R-squared \eqn{r} in the model,
#' without changing the prior ([JAGS_get_inits()] states its node and law).
#' Under \code{gate_action = "redistribute"}, a budget none of whose terms the
#' formula has is not part of the model, and its range is not used.
#' @param allocation Dirichlet allocation of the budget of the full candidate
#' model to its terms, from [R2_dirichlet()] (default flat: concentration 1
#' for every term). A budget of one term has the single concentration of its
#' term, which the linked convention and the kernel laws use.
#' @param inclusion inclusion gates of the terms, which make one fit average
#' over the models of the budget: \code{NULL} (default) for no gates; one
#' probability prior for every term, \code{prior("spike", list(p))} for a
#' common fixed inclusion probability or \code{prior("beta", list(a, b))} for
#' a shared inclusion rate (a beta-binomial prior over the models); or a list
#' of probability priors named by term labels for independent gates of the
#' listed terms (the other terms are always included). A Beta prior in the
#' list is marginally its mean probability for its term; a shared rate needs
#' the single-prior form. With \code{random = R2_random()}, a gate can
#' control each fixed part and each random child separately. For example,
#' \code{"x"}, \code{"1 | g"} and \code{"x | g"} name the fixed effect,
#' random intercept and random slope in block \code{g}. A named gate with
#' \code{prior("spike", list(0))} fixes that leaf off in a split.
#' An inclusion prior whose exclusion probability is
#' below 1e-10 is refused (see the section on conditions).
#' @param gate_action what happens to the share of a term that a model does
#' not contain (a closed gate, the spike of a spike-and-slab total, or a term
#' that the formula lacks or excludes): \code{"remove"} (default) leaves its
#' share unallocated, so that every term keeps the prior it has in the full
#' candidate model in every model; \code{"redistribute"} divides the whole
#' budget among the terms of the model, with the \code{convention} and
#' \code{concentration} of \code{model}. Both coincide for a budget whose
#' terms are all in the model. A budget without this field (created before
#' it existed, e.g., in a saved fit) redistributes.
#' @param dilution a finite exponent \eqn{\omega \ge 0} (default 0, no
#' dilution) that tilts the prior over the configurations of the inclusion
#' gates by the redundancy of the selected design blocks. A supplied
#' exponent applies to the whole formula. See [formula_inclusion()] and Details.
#' @param model the fixed model choices of the budget, from [R2_model()]:
#' the coefficient law, the cross-model convention and concentration, the
#' residual scale \code{sigma} and the factor contrast (defaults: exact law,
#' common convention, inherited concentrations, \code{"sigma"}, orthonormal
#' contrasts).
#' @param random \code{NULL} (default) or a random-effect split from
#' [R2_random()], with which the budget also allocates the variance of the
#' random effects of its formula and owns their standard deviations; see the
#' section on random effects. A budget without one is unavailable in a formula
#' with random effects.
#'
#' @details
#' R-squared budgets are a beta feature for BayesTools formulas. The
#' residual SD scales each term's contribution to the linear predictor. Its
#' fitted coefficients are expressed in residual-SD units.
#'
#' A formula prior list declares a budget with an entry such as
#' \code{R2 = prior_R2(...)}. The name of the entry names the budget: the
#' total R-squared is the formula parameter \code{<parameter>_<name>}
#' (displayed as \code{<name>{total}}), and the share of the budget allocated
#' to a retained term is displayed as \code{<name>[share: <term>]}; both are
#' quantities of [parameter_catalog()] that the estimates tables show and
#' \code{hypothesis_BF()} tests (e.g., \code{"R2{total} > 0.1"} or
#' \code{"R2[share: f] > 0.5"}), with the Beta prior of the total in the model
#' and the Beta marginal of the share under the allocation. The total is the
#' realized conditional R-squared of the model. Under
#' \code{gate_action = "remove"} a budget also has the declared R-squared of
#' the full candidate model, \eqn{r}, as the quantity \code{<name>{full}}: the
#' node \code{<parameter>_<name>_full} when its models can lack some of its
#' terms (see the section on gates below), and the total itself for a budget
#' without gates, a spike or absent terms. The name
#' must be a valid JAGS node name that contains no \code{"intercept"}, does
#' not end in a suffix of the nodes that BayesTools generates
#' (\code{"_ordered"}, \code{"_indicator"}, \code{"_inclusion"},
#' \code{"_variable"}, \code{"_allocation"}, \code{"_gate"}, \code{"_open"},
#' \code{"_rate"}, \code{"_rate_u"}), and neither it nor the
#' names of its nodes is a term label (with the node
#' \code{<parameter>_<name>_full} where the budget has it, which neither a term
#' nor another budget may name).
#' Several budgets are several entries (for example, a
#' budget for compulsory covariates and a separate budget for the tested
#' terms, whose R-squared is then the incremental partial R-squared of the
#' tested terms when their design blocks are orthogonal to the covariates;
#' with correlated blocks it is the share of the tested terms' own signal
#' variance, not their partial R-squared). Every term of a budget must not
#' have its own prior in the list, except a point prior at zero
#' (\code{prior("spike", list(0))} or \code{prior_none()}), which excludes it
#' from the model and from the budget. On a factor term, such a plain point
#' prior becomes the zero spike of \code{prior_factor()} in the budget's
#' contrast and keeps the model weight of the prior, but no other attribute of
#' it (such as \code{"multiply_by"}); an explicit \code{prior_factor()} zero
#' spike keeps its attributes, as in BayesTools 0.5.0. Terms that no budget
#' names keep their own priors.
#'
#' \code{total} and \code{allocation} describe the full candidate model: with
#' its allocation units \eqn{u} (the terms for \code{law = "exact"}, the coded
#' coefficients for the kernels, each with its term's concentration),
#' \deqn{r \sim \textrm{Beta}(a, b), \quad W = r / (1 - r), \quad
#' \phi \sim \textrm{Dirichlet}(\alpha).}
#' A model \eqn{M} that lacks some units of the budget (a term that the
#' formula lacks or excludes, a closed gate, the spike of the total) derives
#' its prior by \code{gate_action}. Under \code{"remove"} (the default) it
#' keeps the prior of the full model: each of its units has the signal
#' variance \eqn{W \phi_u}, the shares of the units it lacks are not
#' allocated, and with \eqn{S} the summed share of its units its realized
#' R-squared is \eqn{W S / (1 + W S) = r S / (1 - r + r S)}, which is
#' \code{<name>{total}}; \code{<name>{full}} is \eqn{r}. The share
#' quantity \code{<name>[share: <term>]} of a retained term is its share of
#' the realized total, \eqn{\phi_t / S}, as under \code{"redistribute"}
#' (a budget that retains one term has none). The share of a term
#' that the formula lacks is drawn (one extra Gamma coordinate of the
#' allocation, aggregated over its coded coefficients for the kernels, which
#' then need the data of all terms of the budget) and not used, so that a
#' separate fit of a model with fewer terms has the prior of that model in a
#' fit with inclusion gates. The \code{convention} and \code{concentration}
#' of \code{model} have nothing to act on: a non-default value together with
#' \code{"remove"} is refused whenever a model with fewer units can occur.
#' Under \code{"redistribute"} the retained units \eqn{u} of \eqn{M} share the
#' whole budget,
#' \deqn{r \sim \textrm{Beta}(a_M, b_M), \quad W = r / (1 - r), \quad
#' \phi \sim \textrm{Dirichlet}(\alpha_M),}
#' with \eqn{(a_M, b_M)} given by the \code{convention} and \eqn{\alpha_M} by
#' the \code{concentration} of \code{model}. With \code{convention = "linked"},
#' the first shape of \code{total} must equal the total concentration
#' \eqn{A} of the full model (the default total is not changed: the error
#' names the required total):
#' the sum of the concentrations of \code{allocation} for the exact law or
#' with \code{concentration = "fixed_total"}, and the sum of the
#' concentrations times the numbers of coded coefficients of the terms for
#' the kernels with inherited concentrations (checked when
#' \code{JAGS_formula()} binds the budget, which then needs the data of all
#' terms of the budget).
#'
#' With the centered design block \eqn{X_t} of a term and its empirical metric
#' \eqn{G_t = X_t^\top C X_t / n}, the coefficients in residual-SD units are
#' \itemize{
#'   \item \code{"exact"}: \eqn{\beta_t = \sqrt{W \phi_t}\, R_t^{-1} u_t},
#'   with \eqn{R_t^\top R_t = G_t} and \eqn{u_t} uniform on the unit sphere,
#'   so the term's signal variance \eqn{\beta_t^\top G_t \beta_t} equals
#'   \eqn{W \phi_t} for every draw and the law of its fitted contribution does
#'   not depend on the contrast;
#'   \item \code{"normal"}: \eqn{\beta_j \sim N(0, W \phi_j / G_{t,jj})};
#'   \item \code{"laplace"}: \eqn{\beta_j \sim
#'   \textrm{Laplace}(0, \sqrt{W \phi_j / (2 G_{t,jj})})}.
#' }
#' When the term blocks are mutually orthogonal, the R-squared of the fitted
#' contributions of the budget equals \code{<name>{total}} for every draw under
#' \code{"exact"}: the total \eqn{r} of the model under \code{"redistribute"},
#' and under \code{"remove"} \eqn{r} when every unit of the budget is open and
#' \eqn{r S / (1 - r + r S)} otherwise. With correlated
#' terms, the signal variance of the whole budget differs from \eqn{W} by the
#' cross products of the terms' contributions. Under \code{"redistribute"} a
#' model with a single retained unit has \eqn{\phi = 1}; under either action
#' a model whose budget retains no term has no signal from it.
#'
#' The prior targets the empirical variance of the fitted contributions,
#' computed with denominator \eqn{n} in the fitted data; unequal cell counts
#' therefore weight the levels of a factor by their frequencies. With
#' treatment contrasts, the intercept prior applies to the reference level
#' rather than to the grand mean. With \code{weights} in [R2_model()], a row
#' with weight \eqn{w_i} counts as \eqn{w_i} observations: the metric is the
#' weighted covariance
#' \eqn{G_t(w) = \sum_i w_i (x_i - \bar{x}_w)(x_i - \bar{x}_w)^\top / \sum_i w_i},
#' and every other average over the rows of the budget (the second moments of
#' the random effects it owns, the geometry of \code{dilution}) is weighted
#' alike. For predictor standardization, \code{formula_scale} uses the
#' weighted mean and the sample SD with denominator \eqn{\sum_i w_i - 1}
#' in the variance (see [R2_model()]).
#'
#' A budget without \code{terms} takes the terms of each formula it binds to,
#' so that formula is its full candidate model. This is what a single fit
#' with inclusion gates needs; models of a model space fitted separately
#' under the \code{"linked"} or \code{"conditioning"} convention or with
#' \code{concentration = "fixed_total"} need explicit \code{terms} naming
#' the full model, because without them each fit is its own full model.
#' Random-effect terms are never terms of a budget; a budget with
#' \code{random} allocates them as described below.
#'
#' The R2 term priors that \code{JAGS_formula()} binds support the prior
#' methods (\code{rng()}, \code{mpdf()}, \code{mcdf()}, \code{mquant()},
#' \code{mean()}, \code{var()}, \code{plot()}) of single coefficients, and of
#' factor levels under the exact law, by deterministic quadrature over the
#' budget. The levels of a factor term are also catalog quantities
#' ([parameter_catalog()]) with the prior law of each level (any level under
#' the exact law, also with unequal cell counts; single coded coefficients
#' under the kernels), which \code{parameter_prior_density()} and
#' \code{hypothesis_BF()} use. On the original scale of declared predictor
#' scales (\code{transform_scaled = TRUE}), a coefficient that the scale
#' transformation multiplies by a constant has its rescaled law. For these
#' scalar targets, region probabilities and prior density ordinates use
#' the marginal law directly. Point hypotheses require a finite positive
#' prior density at the tested value and no atom there. The prior
#' densities of combinations of several parameters of one budget (an
#' original-scale coefficient that combines several fitted coefficients
#' among them) and the common level marginal of the term
#' methods for the kernels with three or more levels or for unequal marginals
#' are unavailable; point hypotheses at a bound of the support of a share, a
#' total or an inclusion rate are refused (the posterior density of the draws
#' has no exact ordinate there).
#'
#' With \code{inclusion} gates or a spike-and-slab \code{total}, one fit
#' averages over the models of the budget. A configuration \eqn{S} of open
#' terms (the open gated terms and the ungated terms) is a model, and given
#' \eqn{S} the coefficients follow exactly the prior of model \eqn{S} as a
#' separate fit under the same \code{gate_action}, \code{convention},
#' \code{concentration} and \code{law} (a gate of a kernel term closes all
#' its coded coefficients). Under \code{"remove"} an open term keeps
#' \eqn{W \phi_t} of the full model and the shares of the closed terms are not
#' allocated: \eqn{r} is Beta(a, b) in every configuration, the allocation is
#' \eqn{\textrm{open}_u \eta_u / \sum_v \eta_v} with the sum over all units,
#' and \code{<name>{total}} is the realized R-squared above. Its prior law
#' (for the prior methods of the total entry, \code{parameter_prior_density()},
#' the prior curves of plots and \code{hypothesis_BF()}) is the mixture over
#' the configurations of the atom at zero (the budget null), Beta(a, b) where
#' every unit is open, and otherwise the law of \eqn{r S / (1 - r + r S)} with
#' \eqn{S} Beta(\eqn{A_O}, \eqn{A - A_O}) independent of \eqn{r} (\eqn{A_O} the
#' summed concentrations of the open units, \eqn{A} those of all units: open,
#' closed and absent); configurations of equal \eqn{A_O} share one component,
#' and its density, distribution function and quantiles are exact up to
#' one-dimensional quadrature and root finding. The inclusion event of the
#' budget is its slab selected and at least one of its retained units open.
#' Given it, \code{<name>{total}} and \code{<name>{full}} use the draws within
#' the event, and \code{<name>{full}} has the declared Beta law (the slab of a
#' spike-and-slab total), also when the budget closes without a spike (all its
#' retained terms gated): \code{JAGS_estimates_table(conditional = TRUE)}
#' summarizes these draws, and \code{hypothesis_BF()} (conditional by default)
#' and \code{parameter_mixed_posterior(conditional = TRUE)} use them. A budget
#' with a retained unit that is always open and without a spike is never
#' closed and has no inclusion event: \code{JAGS_estimates_table(conditional =
#' TRUE)} and \code{hypothesis_BF()} use all draws of \code{<name>{total}} and
#' \code{<name>{full}} (the model-averaged quantities), while
#' \code{parameter_mixed_posterior(conditional = TRUE)} stops with
#' \code{BayesTools_no_inclusion_event} (the quantity has no inclusion gate;
#' use \code{conditional = FALSE}). A budget whose terms the formula all lacks
#' or excludes is the empty configuration: its total and shares are drawn and
#' not used, and \code{<name>{total}} is the point zero (a fixed quantity).
#' The budget is never on: it has no inclusion row in
#' \code{runjags_inference_table()}, and its inclusion event has prior
#' probability zero. Given that event,
#' \code{JAGS_estimates_table(conditional = TRUE)} reports \code{NA} for
#' \code{<name>{total}} and \code{<name>{full}} with a warning that no draw
#' lies in it, while \code{hypothesis_BF(conditional = TRUE)} and
#' \code{parameter_mixed_posterior(conditional = TRUE)} stop with
#' \code{BayesTools_no_inclusion_event} (with \code{event_probability = 0});
#' unconditionally, \code{<name>{full}} keeps its declared law and draws (with
#' the atom of the spike of a spike-and-slab total), and [mix_posteriors()]
#' mixes the total as zero, as for a model without the budget. Mixing the
#' realized total (\code{"<parameter>_<name>"}) across fits with
#' [mix_posteriors()] is refused with \code{BayesTools_R2_unavailable} when a
#' model with prior or posterior probability binds a budget whose formula
#' lacks some of its terms under \code{"remove"} without gates or spike (use
#' \code{gate_action = "redistribute"}, or one fit with inclusion gates on
#' these terms), or a budget with gates or a spike-and-slab total (its fit
#' averages over the models of the budget itself). Under
#' \code{"redistribute"} the allocation is redistributed over the open terms,
#' the total is
#' Beta(a, b) (\code{"common"}), Beta(\eqn{A_S}, b) (\code{"linked"}, sampled
#' as term signals \eqn{g_t G_t / H} with \eqn{G_t} Gamma(\eqn{\alpha_t}) and
#' \eqn{H} Gamma(b)) or Beta(\eqn{a - (A - A_S)}, \eqn{b + (A - A_S)})
#' (\code{"conditioning"}), and \code{"fixed_total"} rescales the
#' concentrations of the open units. The model \eqn{S} is the formula of the
#' fit with the closed terms excluded, as a point prior at zero excludes them:
#' the coded columns of the open terms do not change. A closed main effect
#' therefore leaves its interactions coded as in the full formula (in
#' \code{~ f * x} with \code{x} closed, \code{f:x} keeps its coded columns of
#' the full formula, which are those of a refit of \code{~ f + f:x} with the
#' default declared coding, not the slopes in every level of \code{f} of its
#' R coding; see [JAGS_formula()]). With gates only, the empty configuration
#' is the budget null, with prior probability \eqn{\prod_t (1 - \pi_t)} (or
#' its beta-binomial value). A spike-and-slab total makes the null its own
#' event with the spike weight \eqn{\pi_0}: when every term is gated, the gate
#' prior under the slab is conditioned on a nonempty configuration,
#' \eqn{P(S) = (1 - \pi_0) \pi(S) / (1 - \pi(\emptyset))}; with an ungated term
#' no conditioning is needed. The gates are sampled exactly as a sequence of
#' Bernoulli nodes, each with its probability given the gates before it, so
#' the number of gated terms is not limited. The realized total is zero under
#' the null. The prior methods of the term priors (\code{rng()},
#' \code{mcdf()}, \code{mquant()}, \code{mean()}, \code{var()},
#' \code{plot()}) include the atom at zero of a closed term (\code{mpdf()}
#' is the density of the continuous part), and those of the total entry the
#' atom at zero of the budget null (under \code{"remove"} with the realized
#' totals of the open sets, see above). These prior laws sum over the gate
#' configurations through their open concentrations, exactly and without a
#' limit on the number of gated terms (the configurations are aggregated into
#' at most 65536 distinct states, which few distinct concentrations keep
#' small). A shared Beta(a, b) inclusion rate \eqn{\theta} is the node
#' \code{<parameter>_<name>_rate} and the catalog quantity
#' \code{<name>\{inclusion rate\}}, drawn given the gates as
#' \eqn{\theta | S \sim} Beta(\eqn{a + s}, \eqn{b + K - s}) with \eqn{s} of
#' the \eqn{K} gates open (without changing the sampler of the gates); its
#' prior is Beta(a, b), or, when the gate prior is conditioned on a nonempty
#' configuration, the law of \eqn{\theta} given that condition. Condition
#' events over several terms (and the total) of one gated budget, as in
#' \code{as_mixed_posteriors(conditional = ...)}, use their exact joint prior
#' law. The point mass at zero of a gated coefficient or a total is the
#' exclusion of its term or the null of the budget, tested by the inclusion
#' Bayes factors of \code{runjags_inference_table()} (or, for a total under
#' \code{"redistribute"} or with a law under \code{"remove"}, the region
#' hypothesis \code{"<name>\{total\} > 0"}); the zero total of the empty
#' configuration is no exclusion that a Bayes factor tests, and has no
#' inclusion row. Under either action a share is the term's share of the
#' realized total, undefined where its term is closed, with its law given the
#' term open: it has no atom at zero, and an atom at one where its term can be
#' the only open term, tested by region hypotheses such as
#' \code{"<name>[share: x] >= 1"}.
#' Bridge sampling of a gated or spiked budget is unavailable (the
#' fit is itself the model average) and stops with
#' \code{BayesTools_R2_gated_unavailable}; a budget without gates or a spike
#' whose formula lacks some of its terms under \code{"remove"} is bridge
#' sampled through its total and its Gamma coordinates. Budgets are unavailable for a
#' formula without an intercept under R coding (see [JAGS_formula()]), whose
#' level cells absorb the intercept; the default declared coding keeps the
#' structural zero intercept.
#'
#' When a single budget owns inclusion in its formula, a positive
#' \code{dilution} \eqn{\omega} tilts the declared gate prior
#' \eqn{q_0} (the base law above) under the slab by the design:
#' \eqn{P(G \mid \textrm{slab}) = q_0(G) D(G)^\omega / Z} over the raw gate
#' configurations \eqn{G}, where \eqn{D(G) = \det(Q_S^\top Q_S)} for the
#' stacked orthonormal bases \eqn{Q_t} of the selected design blocks. Each
#' block (the fitted model-matrix columns of a term, interactions included)
#' is residualized on the directions present in every model (a free
#' intercept and the terms that are always included with an uncertain
#' coefficient; a fixed intercept, as with \code{0 +}, adds none), so two
#' scalar predictors with residual correlation \eqn{\rho} have \eqn{D = 1 -
#' \rho^2}, and mutually orthogonal blocks have \eqn{D = 1}. \eqn{D} depends
#' on the column space of each block, not on its basis. With a free intercept
#' the constant is projected out, and the residual column space of a
#' main-effect factor block is the same under every contrast; with a fixed
#' intercept, and for interaction blocks, \eqn{D} follows the fitted columns,
#' which follow the factor \code{contrast} of \code{R2_model()}. With a spike-and-slab
#' \code{total} the spike probability is unchanged and the ungated terms of the budget are selected
#' blocks of every slab configuration; a shared inclusion rate keeps its Beta
#' law given the gates. Up to 12 gated terms, \code{JAGS_formula()} enumerates
#' the configurations. The raw gates keep their base law under the spike.
#' Every prior law, prior draw and inclusion probability of the budget
#' uses this table. The chains of a diluted budget with aliased gated
#' terms start in different maximal nonsingular configurations, so that
#' convergence diagnostics show whether the chains move between them.
#'
#' With more than 12 gates the model evaluates the determinant of the
#' selected blocks during sampling. The full stack must have linearly
#' independent directions after projection, with a numerically resolved
#' determinant. Both the spike and the slab use the tilted raw gates.
#' This changes the distribution of the raw gates and a shared rate under
#' the spike. The spike probability stays as declared, and under the spike
#' all realized gates are closed. Strongly correlated predictors can mix
#' slowly even when the total R-squared mixes well. Check each chain's
#' inclusion frequency and number of switches in the
#' \code{dilution_diagnostics} attribute of [JAGS_estimates_table()].
#'
#' Prior-dependent calculations with more than 12 gates are available for
#' scalar blocks at \code{dilution = 1} and for mutually orthogonal groups
#' of up to 12 gates each at any exponent. The groups are determined after
#' projecting out any blocks that are always in the slab. Laws that need
#' the total concentration of an open set require equal concentrations
#' among free terms of a larger connected scalar group. Where no exact
#' prior calculation is available, the request raises
#' \code{BayesTools_R2_dilution_prior_unavailable}. Fitting, posterior
#' draws and estimates are still available.
#'
#' With other gated or spiked budgets, ordinary spike-and-slab terms or
#' mixtures with a zero branch, the exponent applies jointly to all
#' inclusion owners, as described in [formula_inclusion()]. Each combination
#' of budget spikes retains its declared probability. A slope whose prior is zero
#' on every draw closes its term, and a spike-and-slab intercept stays a
#' compulsory intercept.
#' A term prior that takes the same nonzero value in every branch (a mixture
#' of equal points, an ordered prior with a point total and a fixed
#' allocation) is a known offset, one that is zero in every branch closes the
#' term, and one whose law the dilution does not establish is refused naming
#' the prior.
#' A term whose prior has a character \code{"multiply_by"} attribute enters
#' by the law of its multiplier under the declared priors: a constant (a
#' point prior, an observed number of the model data of \code{JAGS_fit()},
#' or an expression of numbers and data) as that number, zero closing the
#' term; a parameter or an expression that is nonzero with probability one
#' and not constant as an uncertain direction; and one that can be zero as
#' another inclusion owner. A multiplier whose law is not established is
#' refused with \code{BayesTools_R2_unavailable}: a node that is neither a
#' declared parameter nor model data, an operation such as \code{max()}, an
#' expression whose operands share a node (\code{"s - s"}), a nonzero
#' multiplier of a point coefficient whose constancy is not established
#' (\code{"s / (2 * s)"}), a multiplier that shares a node with a varying
#' coefficient, or in \code{JAGS_formula()} alone, which knows neither the
#' model data nor the priors of the fit, a node that the formula does not
#' declare. Under dilution, a term prior or multiplier whose law the
#' declared priors do not establish is refused with
#' \code{BayesTools_R2_unavailable} (such as a Bernoulli prior whose
#' probability is an expression, the realized total or a transformed share
#' of another budget, or a regularized coefficient of another formula); give
#' the term another prior, or set \code{dilution = 0}.
#'
#' Dilution acts between terms, not within one. The columns of one term (the
#' contrasts of a factor, the columns of an interaction) do not penalize one
#' another, while separate terms that carry nearly the same information do,
#' so declaring several columns as separate terms is not equivalent to one
#' multi-column term. Powers and products of uncentered predictors are nearly
#' collinear with the predictors themselves: a predictor and its square with
#' residual correlation 0.985 keep \eqn{1 - \rho^2 = 0.03} of the weight of
#' their joint configuration at \eqn{\omega = 1}. Center a predictor before
#' forming its powers and products unless that penalty is intended; the full
#' model is the same, and its terms are then no longer treated as redundant.
#'
#' The numerical ranks follow one rule. The design columns are first reduced
#' to a small factor with the same cross-products by a tree of Householder
#' QR factorizations over row chunks, so that the working-precision error
#' does not grow with the number of rows. Terms present in every model whose
#' columns agree to working precision are treated as one column (the
#' numerical-rank convention of a regression). A configuration whose
#' smallest singular value is within its working-precision error is treated
#' as aliased and gets zero weight, as exactly aliased blocks do. A
#' direction of a gated term that agrees with the terms present in every
#' model to working precision is treated as part of them, so the term keeps
#' only its remaining directions (an alias with another term through such a
#' direction is not detected). A direction between that cut and the cut
#' amplified by the term's loading on nearly collinear terms present in every
#' model is unresolved, and the configurations that combine the term with
#' another one are then undetermined. The table is refused when these
#' decisions and the errors of the resolved determinants leave more than
#' \eqn{10^{-8}} of the normalized slab law undetermined. This bound covers
#' the effect of the numerical rank decisions and of the determinant errors;
#' the ordinary rounding of the normalization (about \eqn{10^{-15}}) is not
#' part of it.
#'
#' @section Random effects:
#' A budget with \code{random = R2_random()} owns the random effects of its
#' formula (at most one budget of a formula; formulas with random effects need
#' one). Its total is the conditional R-squared: the variance
#' \eqn{B = \sigma^2 W} is the explained variance of the fixed and random
#' terms together (with a Beta \code{total}; a total from a model parameter is
#' described at the end of this section). The allocation \eqn{\phi} is over
#' the terms of the budget, one random-intercept unit (named
#' \code{random_intercept} in
#' [R2_dirichlet()]) when the formula has random intercepts, and one unit for
#' each random slope whose term has no fixed part (a slope without a
#' fixed-effect term, or a budget term excluded by a point prior at zero). A
#' random child of a unit is its random slope (or intercept) in one block. A
#' fixed-effect term with random children splits its share by its fixed share
#' \eqn{\lambda_t} (Beta(1, 1) by default), and the random part of a unit is
#' divided among its children by Dirichlet weights \eqn{\omega_t}:
#' \deqn{\textrm{fixed part of } t: B \phi_t \lambda_t, \quad
#' \textrm{child } c \textrm{ of } t: B \phi_t (1 - \lambda_t) \omega_{tc},}
#' with \eqn{\lambda_t = 0} for a unit without a fixed part. The coefficients
#' of the fixed part follow the exact law with \eqn{W \phi_t \lambda_t} in
#' place of \eqn{W \phi_t}. A child with variance \eqn{v} gets the SD
#' \eqn{\tau = \sqrt{v / m}}, where \eqn{m} is the sum over the child's
#' design columns of their second moments (mean squares over the fitted rows,
#' weighted by the \code{weights} of [R2_model()]):
#' \eqn{m = 1} for a random intercept and, without weights, \eqn{(n - 1) / n}
#' for a standardized slope. With weights the standardized slope has
#' \eqn{m = (W - 1) / W}, where \eqn{W = \sum_i w_i}. A factor with \eqn{K} levels has, in
#' the coding of its block, \eqn{m = (K - 1) / K} with orthonormal and
#' \eqn{m = 1} with mean-difference contrasts, for any design; with treatment contrasts \eqn{m} is the
#' proportion of rows away from the reference level; with independent
#' contrasts in a block without an intercept, whose columns are the \eqn{K}
#' level cells, \eqn{m = 1}. The columns of a factor term whose coding gives
#' them separate SDs (treatment or independent contrasts) all get the same SD,
#' \eqn{\tau^2 \sum_j m_j = v}, so that with treatment contrasts the random
#' intercept is the variation between groups at the reference level. A
#' factor without a fixed-effect term is treatment coded in its block, also
#' in the literal \code{(0 + f | g)}; its level cells need
#' \code{prior_random(g = random_block(contrasts = c(f = "independent")))},
#' and the child of \code{f} then holds the variation between groups that a
#' random intercept would hold (see the examples).
#' The SD nodes are in residual-SD units, \eqn{\sqrt{W \phi_t (1 - \lambda_t)
#' \omega_{tc} / m}}, and the block multiplies them by \code{sigma}. The columns
#' are those the model fits: with unstandardized predictors \eqn{m} contains
#' their squared means, and the allocation no longer describes the centred
#' variation of the slope. The blocks keep the correlation prior of their
#' covariance structure; design correlations and the correlations of the
#' random coefficients are not allocated, so the realized R-squared equals
#' the total for orthogonal, centred designs and on average otherwise. The
#' marginal R-squared, \eqn{r \sum_t \phi_t \lambda_t} when all leaves
#' are open, is the catalog quantity
#' \code{<name>\{marginal\}} (a structural zero when the budget has no
#' fixed-effect term, which hypothesis tests refuse as a fixed quantity with
#' \code{BayesTools_hypothesis_fixed}); the fixed shares and the weights are
#' \code{<name>[fixed share: <term>]} and
#' \code{<name>[weight: <unit>, <block>]}, and the random units have shares
#' like the terms. Named concentrations of the allocation describe the full
#' candidate model, as without a split: they name every term of the budget
#' once (a term that the formula lacks, or excludes by a point prior at zero,
#' is a valid name) and every random unit of the
#' formula once (\code{random_intercept}, and each random slope without a fixed
#' part by its label). A name that is neither is refused in every formula,
#' also one without random units or with every term excluded.
#'
#' A single \code{inclusion} prior gates every fixed part and random child
#' with a positive share in the full model. A named list gates just the
#' specified leaves. Use the resolved block name, including any explicit
#' name or automatic suffix. For a spike-and-slab total, the slab requires
#' at least one open leaf. A fixed share of zero or one leaves the
#' corresponding zero part out of the gate law.
#'
#' Let \eqn{S} be the sum of the full-model fractions of the open leaves.
#' Each closed leaf contributes zero. Under \code{"remove"} an open leaf
#' keeps its variance from the full model and the realized total is
#' \eqn{T = r S / (1 - r + r S)}. Under \code{"redistribute"} every open
#' variance is divided by \eqn{S} and \eqn{T = r} when any leaf is open.
#' When no leaf is open both totals are zero in the realized model.
#' The marginal R-squared is \eqn{T} times the open fixed fraction divided
#' by \eqn{S}, or zero when no fixed leaf is open. Unit shares divide the
#' sum of their open fractions by \eqn{S} and are missing when the unit
#' is closed. Fixed shares and child weights report the full-model split.
#'
#' A closed random slope has zero SD. The block keeps its full correlation
#' prior and correlations involving a zero SD are undefined. To fit one
#' configuration for [JAGS_bridgesampling()], keep the full formula and
#' name the leaves to close in \code{inclusion}, for example
#' \code{list("x | g" = prior("spike", list(0)))}. Dropping a slope from
#' the formula can change the split and the dimension of the LKJ prior.
#' Dropping the fixed part of a slope leaves a random-only unit. Use a
#' zero inclusion probability on the fixed leaf to keep the original split.
#' A stochastic gate or spike-and-slab total requires a noncentered
#' parameterization and precludes bridge sampling.
#'
#' In a formula with random effects, a split reserves these labels: no
#' fixed-effect term or random slope can be labelled \code{random_intercept}
#' or \code{<name>_marginal}, no random slope \code{intercept}, and no
#' fixed-effect term like a node that the split generates,
#' \code{<name>_fixed_share_<term>} or \code{<name>_children_<unit>} (as
#' \code{<name>} and \code{<name>_allocation} for every budget). In
#' \code{JAGS_fit()}, the names that the split adds to the model (the fixed
#' shares and children weights, the Gamma coordinates
#' \code{prior_par_eta_<parameter>_<name>_children_<unit>}, the SDs of the owned
#' blocks, and the marginal R-squared \code{<parameter>_<name>_marginal}, a
#' parameter of the fit) cannot be the name, or the root of an indexed name,
#' of an entry of the model's \code{prior_list}, a coefficient or node of
#' another formula, or (the marginal R-squared) an \code{add_parameters}
#' entry.
#'
#' A coefficient with random slopes has the additional scale factor
#' \eqn{\sqrt{\lambda_t}} in its marginal prior. The squared SD of a
#' child has the law of \eqn{W \phi_t (1 - \lambda_t) \omega_{tc} / m}.
#' [parameter_prior_density()] and [hypothesis_BF()] use these laws for
#' single coefficients, projections within one term, SDs and variances,
#' including an SD rescaled to its original predictor units. Under
#' \code{"remove"} the marginal law of a gated leaf has a point mass at
#' zero equal to its exclusion probability. Conditioning on inclusion
#' uses the open leaf's law.
#'
#' The prior law of an original-scale SD that combines several columns
#' and that of the marginal R-squared (other than its structural zero)
#' remain unavailable (\code{BayesTools_R2_density_unavailable}). If a
#' gate can close part of a unit, this also applies to realized unit
#' shares, the realized total under \code{"remove"}, and the coefficient,
#' SD and variance laws under \code{"redistribute"}. Draws and summaries
#' remain available.
#' A split requires the exact law, the common convention and inherited
#' concentrations. Dilution, a homogeneous-SD block whose SD spans several
#' units, a random slope of a term with its own prior, SD priors, SD sources
#' and variance allocations of owned blocks, the \code{"centered"}
#' parameterization, and the \code{"mean_centered"} parameterization
#' requested by a block with a fixed share fixed at one (whose SD is exactly
#' zero; use the noncentered parameterization, which the top-level
#' \code{prior_random(parameterization = "mean_centered")} gives such a
#' block) are refused with
#' \code{BayesTools_R2_random_unavailable}; a child whose columns have no
#' second moment (also a constant predictor that \code{formula_scale} cannot
#' standardize), a reserved label, a name of the split that another name of
#' the model uses, and a named concentration that is neither a term nor a unit
#' with \code{BayesTools_R2_invalid}.
#'
#' A structured block is one child of the fixed term of its index, or a
#' random-only unit if that term is absent. A combined index in \code{cs()}
#' or \code{hcs()} corresponds to the interaction of its variables.
#' A continuous-time \code{car(time | g)} has its own \code{car(time)}
#' unit, separate from a fixed trend in \code{time}. Name its gate
#' \code{"time | g"}. A single gate controls the whole structured child
#' and the reported correlation is undefined when that child is closed.
#' The shared SD of \code{cs()}, \code{ar1()} and \code{car()} has second
#' moment divisor 1. In \code{hcs()} and \code{har()}, independent
#' Dirichlet(1, ..., 1) weights \eqn{w_k} allocate the child's variance
#' \eqn{v} across levels. Each level SD is \eqn{\sqrt{v w_k/p_k}}, where
#' \eqn{p_k} is its proportion of the fitted rows, weighted when the
#' budget uses row weights. The catalog labels the weights
#' \code{<name>[weight: <unit> | <block>, <level>]}.
#'
#' For a known between-group covariance [random_group_covariance()] in an
#' \code{id()}, \code{diag()} or \code{us()} block, each row's contribution
#' to a child's second moment is multiplied by \eqn{K_{gg}}, its group's
#' diagonal entry of the fitted kernel after ordering and scaling. For
#' \code{"cor"} and \code{"cor0"} this entry is one.
#'
#' With \code{total = parameter_source("tau")}, with or without \code{random},
#' the variance that the budget allocates is \eqn{B = \tau^2}, the square of
#' a scalar SD parameter of the model that has its own prior (for example, the
#' total heterogeneity of a meta-analysis, which the budget divides among the
#' moderators and the random-effect components); no R-squared and no residual
#' SD enter. The fixed part of term \eqn{t} has \eqn{B \phi_t \lambda_t} and
#' its random child \eqn{c} has \eqn{B \phi_t (1 - \lambda_t) \omega_{tc}},
#' as above: the coefficients are \eqn{\sqrt{B \phi_t \lambda_t}} times the
#' map and direction of the exact law, and the SD of a child is
#' \eqn{\sqrt{B \phi_t (1 - \lambda_t) \omega_{tc} / m}}, both in the units
#' of \eqn{\tau} (\code{sigma} of [R2_model()] is unused; a non-default value
#' is refused). The source must be defined only by its prior in the
#' \code{prior_list} of [JAGS_fit()] (not also by the data or the model
#' syntax): a prior whose support excludes negative values and has no point
#' mass, or a point prior at a nonnegative number, which makes \eqn{\tau} a
#' constant; [JAGS_fit()] checks it. An \code{init_range} attribute of that
#' prior sets the initial value of \code{tau}. The budget then has no total
#' and no marginal R-squared quantity; its shares, fixed shares and weights keep
#' their quantities and prior distributions, and \code{tau} is reported as the
#' model parameter it is. The prior distributions of its coefficients and SDs
#' (also their \code{mean()}) are unavailable
#' (\code{BayesTools_R2_density_unavailable}), as their law is a product with
#' the prior of \code{tau}; prior draws (\code{rng()}, after [JAGS_fit()]
#' recorded the prior of \code{tau}), posterior draws, summaries and bridge
#' sampling are available. With a continuous mixture prior of \code{tau},
#' \code{rng()} of a coefficient, posterior draws and summaries remain
#' available, while joint prior draws of the model
#' (\code{BayesTools_R2_source_unavailable}) and bridge sampling (as for any
#' mixture prior) are not. Inclusion gates, dilution, a prior of \code{tau}
#' with a point mass other than a point prior (a spike, a discrete prior, or a
#' mixture or spike and slab with such a component), the kernel laws and the
#' linked and conditioning conventions are not yet available with an external
#' total (\code{BayesTools_R2_source_unavailable}), nor is a block that its
#' \code{random_block()} requests to be mean-centered owned by a budget whose
#' \code{tau} is a point at zero, which makes its SDs zero
#' (\code{BayesTools_R2_random_unavailable}); the top-level
#' \code{"mean_centered"} of \code{prior_random()} compiles such a block
#' noncentered. A budget with an external total whose terms the formula all
#' lacks or excludes is not bound under either \code{gate_action} (it defines
#' no R-squared, and no quantity reads its allocation), after the checks that
#' apply when it retains a term: the named concentrations of a split, the
#' dilution and, under \code{"remove"}, the refusals for absent terms (a
#' non-default \code{convention} or \code{concentration} stops with
#' \code{BayesTools_R2_gate_action_conflict}). A row-shaped source, an
#' attribute on the source that the budget would drop, a non-default
#' \code{sigma}, and a source that is a term or node of its formula, has no
#' prior in \code{prior_list}, is also data or a node of the model syntax or
#' the output of a formula, or whose prior is not scalar or admits negative
#' values are refused with \code{BayesTools_R2_source_invalid}.
#'
#' @section Conditions:
#' Invalid budgets and bindings stop with \code{BayesTools_R2_invalid};
#' unavailable results with \code{BayesTools_R2_unavailable} (with
#' \code{BayesTools_R2_unbound} for a term prior used before
#' \code{JAGS_formula()} binds it, and \code{BayesTools_R2_density_unavailable}
#' for an implied distribution); a coefficient state outside the support of
#' the budget with \code{BayesTools_R2_invalid_state} (also
#' \code{BayesTools_marglik_out_of_support}). An inclusion prior of a gate or
#' of a spike-and-slab total whose exclusion probability is below 1e-10
#' (strictly; 1e-10 is admitted; for a shared rate, that of a term whose other
#' gated terms are included), or that leaves a gated term of an undiluted
#' budget an exclusion probability below 1e-10 under the slab of a
#' spike-and-slab total, stops with \code{BayesTools_R2_invalid}: the sampler
#' receives the inclusion probability as a double. A diluted budget without a gated
#' term, a gated term absorbed by the terms present in every model, a slab
#' without a nonsingular configuration, a gated term that no nonsingular slab
#' configuration includes (aliased with the ungated terms of a spiked budget),
#' and a name of the generated conditional-probability constants
#' (\code{<parameter>_<budget>_gate_slab<t>}) that the formula already uses
#' (or, in \code{JAGS_fit()}, the output or data of another formula, the
#' model \code{data}, the node of an indexed \code{prior_list} entry such as
#' \code{<name>[1]}, or a node that the model syntax defines or reads)
#' stop with \code{BayesTools_R2_invalid}; an unsupported inclusion owner, an
#' unresolved full design above the table size, a slab inclusion or exclusion
#' probability of a gated term below the resolution of double-precision
#' probabilities, a realized inclusion probability (with the probability
#' that the spike is on) below that resolution, a positive configuration
#' weight \eqn{D^\omega} beyond the range of double-precision numbers, and a
#' conditional gate probability that the sampler cannot represent with
#' \code{BayesTools_R2_unavailable}; a slab law that the rank rule leaves
#' undetermined (an alias at a small exponent, an unresolved direction, a
#' loading on nearly collinear terms present in every model, or an exponent
#' that amplifies working-precision error) with
#' \code{BayesTools_R2_dilution_ambiguous_rank}; the refusals of a
#' random-effect split (see the section on random effects) with
#' \code{BayesTools_R2_random_unavailable}, which also inherits
#' \code{BayesTools_R2_unavailable}; those of an external total with
#' \code{BayesTools_R2_source_invalid} (also \code{BayesTools_R2_invalid}) and
#' \code{BayesTools_R2_source_unavailable} (also
#' \code{BayesTools_R2_unavailable}). An \code{init_range} attribute of the
#' \code{total} that is malformed, outside (0, 1), of zero prior probability
#' or fixed at one (the total R-squared must start below one), or that is set
#' on the spike-and-slab total itself, its spike or its inclusion prior or on
#' a \code{parameter_source()} total, stops with
#' \code{BayesTools_init_range_invalid}; when initial values are drawn, so do
#' the attribute on a total under the \code{"linked"} convention with gates or
#' a spike-and-slab total (where \eqn{r} is no node of its own) and on the
#' other priors of a budget (see [JAGS_get_inits()]). Under
#' \code{gate_action = "remove"}, a
#' non-default \code{convention} or \code{concentration} of \code{R2_model()}
#' where a model with fewer units can occur (gates, a spike-and-slab total, or
#' a term that the formula lacks or excludes) stops with
#' \code{BayesTools_R2_gate_action_conflict} (also
#' \code{BayesTools_R2_invalid}): use the defaults
#' (\code{convention = "common"}, \code{concentration = "inherited"}) or
#' \code{gate_action = "redistribute"}. Under R coding
#' (\code{attr(formula, "coding") <- "R"}), a retained term whose design
#' columns differ from its columns in the full candidate model, because a term
#' that the formula lacks codes its factors, stops with
#' \code{BayesTools_R2_coding_conflict} (also \code{BayesTools_R2_invalid}):
#' use the default declared coding or \code{gate_action = "redistribute"}. A
#' candidate design that cannot be built (such as an absent factor with one
#' level) stops with \code{BayesTools_R2_invalid}. The \code{weights} of
#' [R2_model()] stop \code{JAGS_formula()} with
#' \code{BayesTools_R2_weights_invalid} (also \code{BayesTools_R2_invalid})
#' when the formula data lack their column, when it is not numeric, when a
#' weight is zero, negative, missing or infinite, when the budgets of one
#' formula declare different weights, or when standardization is requested
#' and the sum of weights is nonfinite or at most one. All inherit
#' \code{BayesTools_R2_condition}. A constant name that a coefficient of
#' another formula or the model's \code{prior_list} uses stops
#' \code{JAGS_fit()} with its error for clashing node names. Linear
#' combinations of several parameters of one budget stop with
#' \code{BayesTools_formula_measure_unavailable}.
#'
#' @return \code{prior_R2} returns an object of class
#' \code{"BayesTools_R2_budget"}.
#'
#' @examples
#' # the defaults: every term of the formula without its own prior, a
#' # uniform total R-squared, a flat allocation, exact allocation
#' prior_R2()
#'
#' budget <- prior_R2(
#'   terms      = c("x", "f"),
#'   total      = prior("beta", list(alpha = 1, beta = 1)),
#'   allocation = R2_dirichlet(c(x = 1, f = 2)),
#'   model      = R2_model(law = "exact", convention = "common")
#' )
#' budget
#'
#' # formula prior list of a model 'mu ~ x + f': the entry name 'R2' names
#' # the budget
#' formula_prior_list <- list(
#'   intercept = prior("normal", list(0, 10)),
#'   R2        = budget
#' )
#'
#' \dontrun{
#' # ANCOVA: compare the models with and without the factor f
#' set.seed(1)
#' data <- data.frame(f = factor(rep(c("a", "b", "c"), each = 20)), x = rnorm(60))
#' data$y <- 0.5 * (data$f == "b") + 0.3 * data$x + rnorm(60)
#'
#' fit_model <- function(formula){
#'   arguments <- list(
#'     model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'     data = list(y = data$y, N = nrow(data)),
#'     prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'     formula_list = list(mu = formula),
#'     formula_data_list = list(mu = data),
#'     formula_prior_list = list(mu = formula_prior_list)
#'   )
#'   fit <- do.call(JAGS_fit, arguments)
#'   marglik <- do.call(JAGS_bridgesampling, c(list(fit = fit,
#'     log_posterior = function(parameters, data){
#'       sum(dnorm(data$y, parameters[["mu"]], parameters[["sigma"]], log = TRUE))
#'     }), arguments[-1]))
#'   list(fit = fit, marglik = marglik, prior_weights = 1)
#' }
#'
#' # the same budget in both models: without f, x keeps its prior of the
#' # model with f (gate_action = "remove") and all of the realized R-squared
#' models <- models_inference(list(fit_model(~ x), fit_model(~ x + f)))
#' inference <- ensemble_inference(models, parameters = "mu_f",
#'   is_null_list = list(mu_f = c(TRUE, FALSE)), conditional = FALSE)
#' inference$mu_f$BF
#'
#' # posterior summaries in residual-SD units, with factor levels
#' runjags_estimates_table(models[[2]]$fit, transform_factors = TRUE, apply_modifiers = FALSE)
#'
#' # implied prior distributions: the total R-squared and a coefficient
#' priors <- attr(models[[2]]$fit, "prior_list")
#' plot(priors$mu_R2)
#' plot(priors$mu_x)
#'
#' # one fit averaging over the models of the budget: a shared inclusion rate
#' # (beta-binomial model prior) and a spike-and-slab total for the budget null
#' gated <- prior_R2(
#'   total     = prior_spike_and_slab(prior("beta", list(1, 1)),
#'                                    prior_inclusion = prior("spike", list(0.5))),
#'   inclusion = prior("beta", list(1, 1)),
#'   model     = R2_model(contrast = "meandif")
#' )
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'   data = list(y = data$y, N = nrow(data)),
#'   prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'   formula_list = list(mu = ~ x + f), formula_data_list = list(mu = data),
#'   formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 10)), R2 = gated))
#' )
#' runjags_inference_table(fit)   # inclusion of the budget and of each term
#' runjags_estimates_table(fit, conditional = TRUE)
#'
#' # a budget that also owns the random effects: the fixed and random parts of
#' # x share its allocation, and the random intercept is a unit of its own
#' data$g <- factor(rep(1:6, 10))
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'   data = list(y = data$y, N = nrow(data)),
#'   prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'   formula_list = list(mu = ~ x + f + (1 + x | g)), formula_data_list = list(mu = data),
#'   formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 10)),
#'                                       R2 = prior_R2(random = R2_random()))),
#'   formula_random_prior_list = list(mu = prior_random()),
#'   formula_scale_list = list(mu = list(x = TRUE))
#' )
#' runjags_estimates_table(fit)   # R2{marginal}, R2[fixed share: x], sd(x), ...
#'
#' # the level cells of f in each group, without a random intercept: the
#' # literal (0 + f | g) is treatment coded (m is the proportion of rows away
#' # from the reference level), so the block declares independent contrasts,
#' # which code the three cells (m = 1)
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:N){ y[i] ~ dnorm(mu[i], 1 / pow(sigma, 2)) } }",
#'   data = list(y = data$y, N = nrow(data)),
#'   prior_list = list(sigma = prior("invgamma", list(1, 1))),
#'   formula_list = list(mu = ~ x + (0 + f | g)), formula_data_list = list(mu = data),
#'   formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 10)),
#'                                       R2 = prior_R2(random = R2_random()))),
#'   formula_random_prior_list = list(mu = prior_random(
#'     g = random_block(contrasts = c(f = "independent"))))
#' )
#' runjags_estimates_table(fit)   # R2[share: f], sd(f[a]), ...
#'
#' # a meta-analysis: the budget divides the total heterogeneity tau^2 among a
#' # moderator and the study effects
#' studies <- data.frame(x = rnorm(10), study = factor(1:10))
#' studies$y <- 0.2 * studies$x + rnorm(10, 0, 0.3)
#' fit <- JAGS_fit(
#'   model_syntax = "model{ for(i in 1:K){ y[i] ~ dnorm(mu[i], 1 / v[i]) } }",
#'   data = list(y = studies$y, v = rep(0.05, 10), K = 10),
#'   prior_list = list(tau = prior("normal", list(0, 0.5), list(0, Inf))),
#'   formula_list = list(mu = ~ x + (1 | study)), formula_data_list = list(mu = studies),
#'   formula_prior_list = list(mu = list(intercept = prior("normal", list(0, 1)),
#'     R2 = prior_R2(total = parameter_source("tau"), random = R2_random()))),
#'   formula_random_prior_list = list(mu = prior_random()),
#'   formula_scale_list = list(mu = list(x = TRUE))
#' )
#' runjags_estimates_table(fit)   # R2[share: x], R2[share: random_intercept], tau, ...
#' }
#'
#' @seealso [R2_model()], [R2_dirichlet()], [R2_random()], [JAGS_formula()], [prior_factor()]
#' @export
prior_R2 <- function(terms = NULL, total = prior("beta", list(1, 1)), allocation = R2_dirichlet(),
                     inclusion = NULL, gate_action = c("remove", "redistribute"), dilution = 0,
                     model = R2_model(), random = NULL){

  dilution_supplied <- !missing(dilution)
  # (positional calls of the earlier signatures reach the new arguments)
  .bt_R2_check_argument_order(gate_action, dilution)
  # the total becomes the Beta shapes of the budget, or the source of an
  # external total, whose initial value the prior of its parameter declares;
  # an improper prior is refused in each argument where it is first validated
  .bt_refuse_nested_improper(total, "total", "an R-squared prior")
  # an external total, the square of an SD parameter of the model
  # (R/priors-R2-source.R)
  source <- if(.bt_R2_is_source_total(total)) total
  if(!is.null(source)){
    .JAGS_check_init_range_consumed(total, "the 'total' parameter source of prior_R2()", "total")
  }
  shapes <- .bt_R2_validated({
    check_R2_model(model)
    if(!is.null(terms)){
      terms <- .bt_R2_check_terms(terms)
    }
    .bt_refuse_nested_improper(allocation, "allocation", "an R-squared prior")
    .bt_R2_check_allocation_spec(allocation)
    .bt_refuse_nested_improper(inclusion, "inclusion", "an R-squared prior")
    .bt_R2_check_inclusion(inclusion, terms, split = !is.null(random))
    if(dilution_supplied){
      dilution <- .bt_R2_check_dilution(dilution)
    }
    gate_action <- .bt_R2_check_gate_action(gate_action)
    if(is.null(source)) .bt_R2_check_total(total) else .bt_R2_check_source_total(total, model)
  })
  # the range of the start of r declared on the Beta total (or its slab)
  total_init_range <- if(is.null(source)) .bt_R2_total_init_range(total)
  .bt_R2_check_source_budget(source, model, inclusion, if(dilution_supplied) dilution else 0)
  .bt_refuse_nested_improper(random, "random", "an R-squared prior")
  .bt_R2_check_random_budget(random, model, if(dilution_supplied) dilution else 0)
  # gates and a spike make models with fewer units, whose prior "remove"
  # takes from the full model without a convention or concentration
  if(!is.null(inclusion) || !is.null(shapes[["inclusion"]])){
    .bt_R2_check_gate_action_model(gate_action, model,
      if(!is.null(inclusion)) "inclusion gates close terms" else "the spike of the spike-and-slab 'total' removes every term")
  }

  output <- list(
    terms         = terms,
    alpha         = NULL,
    a             = shapes[["a"]],
    b             = shapes[["b"]],
    total_inclusion = shapes[["inclusion"]],
    inclusion     = NULL,
    allocation    = allocation,
    inclusion_spec = inclusion,
    implicit      = is.null(terms),
    law           = model$law,
    convention    = model$convention,
    concentration = model$concentration,
    sigma         = model$sigma,
    contrast      = model$contrast,
    model         = model,
    name          = NULL
  )
  # a supplied exponent is recorded (later stages distinguish it from an
  # omitted one); an omitted one leaves the budget as before
  if(dilution_supplied){
    output$dilution <- dilution
  }
  # a random-effect split (R/priors-R2-random.R) is recorded only when given,
  # so that a budget without one is the same object as before
  if(!is.null(random)){
    output$random <- random
  }
  # an external total likewise (R/priors-R2-source.R)
  if(!is.null(source)){
    output$source <- source
  }
  # and the range of the start of the total (R/JAGS-prior-inits-range.R)
  if(!is.null(total_init_range)){
    output$total_init_range <- total_init_range
  }
  # the action is recorded only when it removes: a budget without the field
  # (also one saved before the option) redistributes, as before
  if(identical(gate_action, "remove")){
    output$gate_action <- gate_action
  }
  class(output) <- c("BayesTools_R2_budget", "list")
  if(is.null(terms)){
    return(output)
  }

  .bt_R2_resolve_budget(output, terms)
}

# The budget 'budget' over the terms 'terms' (given to prior_R2() or resolved
# when JAGS_formula() binds a budget without terms): the concentrations of the
# allocation and the inclusion gates of the terms, and the checks of the
# shapes that the concentrations decide.
.bt_R2_resolve_budget <- function(budget, terms){

  budget$terms <- terms
  .bt_R2_validated({
    budget$alpha <- stats::setNames(.bt_R2_allocation_alpha(budget$allocation, terms, positional = !budget$implicit,
                                                            extra_names = !is.null(budget$random)), terms)
    budget$inclusion <- .bt_R2_check_inclusion(budget$inclusion_spec, terms, split = !is.null(budget$random))
  })

  # the full-model total concentration is known here unless a kernel law
  # inherits the concentrations (then it needs the term dimensions)
  if(identical(budget$convention, "linked") &&
     (identical(budget$law, "exact") || identical(budget$concentration, "fixed_total"))){
    .bt_R2_check_linked_shape(budget, sum(budget$alpha))
  }
  alpha <- budget$alpha
  if(identical(budget$convention, "conditioning") && identical(budget$concentration, "inherited") &&
     identical(budget$law, "exact") && budget$a - sum(alpha) + min(alpha) <= 0){
    .bt_R2_stop(paste0("The 'conditioning' convention needs a - sum(alpha) + min(alpha) > 0, with a the first shape of ",
         "'total' and alpha the concentrations of 'allocation', so that every model has a positive first shape",
         if(!is.null(budget$name)) paste0(" (budget '", budget$name, "')"), "."))
  }

  budget
}

#' @title Fixed model choices of an R-squared budget prior
#'
#' @description \code{R2_model()} declares the fixed choices of a
#' [prior_R2()] budget: the coefficient law, how a model of a model space
#' derives its prior from the full candidate model, the residual scale, and
#' the factor contrast. These are fixed model choices, not parameters with
#' prior distributions; one specification can serve several budgets.
#'
#' @param law coefficient law: \code{"exact"} (default) allocates squared
#' signal magnitudes exactly, with a fair sign for one-column terms and a
#' uniform direction in the term's coefficient space (in the empirical design
#' metric) for multi-column terms; \code{"normal"} is the normal kernel of the
#' R2D2M2 prior and \code{"laplace"} the double-exponential kernel of the R2D2
#' prior, both allocating the budget over the individual coded coefficients,
#' each with the concentration of its term.
#' @param convention how a model derives the Beta shapes of its total from
#' the \code{total} = Beta(a, b) of the full candidate model, with \eqn{A} the
#' total concentration of the full model and \eqn{A_M} the total concentration
#' retained by model \eqn{M}: \code{"common"} (default) uses Beta(a, b) in
#' every model; \code{"linked"} uses Beta(\eqn{A_M}, b), so the first shape of
#' \code{total} must equal \eqn{A}; \code{"conditioning"} keeps
#' \eqn{a_M - A_M} and \eqn{a_M + b_M} equal to \eqn{a - A} and \eqn{a + b}.
#' @param concentration concentrations of the retained units:
#' \code{"inherited"} (default) keeps the concentrations of the allocation;
#' \code{"fixed_total"} rescales them in every model to the sum of the
#' concentrations of the allocation (under the kernel laws, whose units are the
#' coded coefficients, the full model's too). Both \code{convention} and
#' \code{concentration} shape the prior of a model with fewer units under
#' \code{gate_action = "redistribute"} of [prior_R2()]; under its default
#' \code{"remove"}, every model keeps the prior of the full model with the
#' declared concentrations of the allocation, and a non-default value is
#' refused for a budget whose models can lack some of its units (gates, a
#' spike-and-slab total, or a term that the formula lacks).
#' @param sigma residual standard deviation that multiplies the coefficients,
#' as the \code{"multiply_by"} attribute of a formula prior: the name of a
#' parameter of the model (default \code{"sigma"}) or a positive number. A
#' budget whose total is a model parameter
#' (\code{total = parameter_source("tau")}) does not use it: its coefficients
#' and random-effect SDs are in the units of that parameter, and a non-default
#' \code{sigma} is refused.
#' @param weights the name of a numeric column of the formula data with a
#' positive weight for every row, or \code{NULL} (also when omitted) for
#' rows that count once. A row with weight \eqn{w_i} is \eqn{w_i}
#' observations with the same predictors, each with residual SD
#' \code{sigma}: the mean of these observations has variance
#' \eqn{\sigma^2 / w_i}. A likelihood such as
#' \code{dnorm(mu[i], w[i] / pow(sigma, 2))} is the likelihood of the row
#' means; with an unknown \code{sigma}, the posterior of the single
#' observations also needs their within-row sum of squares. The budget
#' measures the signal over these observations with the weighted metric (see
#' Details of [prior_R2()]): under the conditions stated there for the total
#' to equal the realized R-squared (the exact law and mutually orthogonal
#' blocks), the total is the R-squared of the single observations,
#' \eqn{V / (V + \sigma^2)} with \eqn{V} the weighted variance of the fitted
#' contributions. The trials of binomial rows are their weights: the prior of
#' \code{cbind(successes, failures)} data is that of the same data as 0/1
#' rows when both forms give the budget the same predictors.
#' With \code{formula_scale}, every selected predictor in this formula uses
#' the weighted mean and sample variance
#' \eqn{\sum_i w_i (x_i - \bar{x}_w)^2 / (\sum_i w_i - 1)}.
#' Integer weights give the same standardization as repeating each row
#' that many times. Fractional weights are allowed. Standardization requires
#' a finite sum of weights greater than one. Multiplying all weights by
#' a constant leaves the budget averages for a given design unchanged but
#' can change the standardized design, even for equal weights. Weights
#' known only up to a constant, such as relative precisions, must be scaled
#' by the caller to the numbers of observations they stand for. A weight of
#' zero is refused rather than dropped (the row still enters the caller's
#' likelihood): remove such rows from the data of the model. The budgets of
#' one formula must declare the same weights.
#' @param contrast contrast of the factor terms of the budget:
#' \code{"orthonormal"} (default), \code{"meandif"}, or \code{"treatment"};
#' used only when the budget contains a factor term.
#' @param model an R-squared budget specification to validate.
#' @param name argument name used in validation messages.
#' @param x an R-squared budget specification.
#' @param ... additional arguments, currently unused.
#'
#' @return \code{R2_model()} returns an object of class \code{"R2_model"}
#' with the five choices, and \code{weights} after \code{sigma} when they are
#' given (a specification without the field, such as one saved by an earlier
#' version, has none); \code{check_R2_model()} and \code{print()} return
#' their validated input invisibly.
#'
#' @examples
#' model <- R2_model(law = "normal", convention = "linked")
#' model
#' # binomial rows with their numbers of trials in the column 'trials'
#' R2_model(sigma = pi / sqrt(3), weights = "trials")
#' # one specification for two budgets of a formula prior list
#' list(
#'   covariates = prior_R2(terms = c("age", "sex"), model = model,
#'                         total = prior("beta", list(2, 2))),
#'   tested     = prior_R2(terms = "treatment", model = model)
#' )
#'
#' @seealso [prior_R2()], [R2_dirichlet()]
#' @export
R2_model <- function(law = "exact", convention = "common", concentration = "inherited",
                     sigma = "sigma", weights, contrast = "orthonormal"){

  # (a data-variable input: omitted means absent)
  if(missing(weights)){
    weights <- NULL
  }
  # a positional call of the signature of BayesTools 0.5.0 passes its
  # contrast as the unnamed fifth argument, now 'weights'; passed by its name
  # (also a partial one), 'weights' may name any column
  supplied <- names(sys.call())
  weights_named <- !is.null(supplied) && any(nzchar(supplied) & startsWith("weights", supplied))
  if(missing(contrast) && !weights_named && is.character(weights) && length(weights) == 1L &&
     weights %in% .bt_R2_contrasts){
    .bt_R2_stop(paste0("The contrast '", weights, "' was passed to 'weights': R2_model() takes 'weights' before ",
      "'contrast'. Pass 'contrast =' by name, or 'weights =' by name for a weights column named '", weights, "'."))
  }
  output <- list(
    law           = law,
    convention    = convention,
    concentration = concentration,
    sigma         = sigma
  )
  # recorded only when given, so that a model without weights is the object
  # of earlier versions
  if(!is.null(weights)){
    output$weights <- unname(weights)
  }
  output$contrast <- contrast
  class(output) <- "R2_model"
  check_R2_model(output)
  output
}

#' @rdname R2_model
#' @export
check_R2_model <- function(model, name = "model"){

  fields <- c("law", "convention", "concentration", "sigma", "contrast")
  weighted_fields <- c("law", "convention", "concentration", "sigma", "weights", "contrast")
  .bt_R2_validated({
    if(!is.list(model) || !inherits(model, "R2_model") ||
       !(identical(names(model), fields) || identical(names(model), weighted_fields))){
      stop(paste0("'", name, "' must be a specification from 'R2_model()'."), call. = FALSE)
    }
    check_char(model$law, "law", allow_values = .bt_R2_laws, allow_NA = FALSE)
    check_char(model$convention, "convention", allow_values = .bt_R2_conventions, allow_NA = FALSE)
    check_char(model$concentration, "concentration", allow_values = .bt_R2_concentrations, allow_NA = FALSE)
    check_char(model$contrast, "contrast", allow_values = .bt_R2_contrasts, allow_NA = FALSE)
    sigma <- model$sigma
    if(is.character(sigma)){
      check_char(sigma, "sigma", allow_NA = FALSE)
      .bt_check_jags_node_name(sigma, "sigma")
    }else{
      check_real(sigma, "sigma", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
    }
    if("weights" %in% names(model)){
      check_char(model$weights, "weights", allow_NA = FALSE)
      if(!nzchar(trimws(model$weights))){
        stop("The 'weights' argument must name a column of the formula data.", call. = FALSE)
      }
    }
  })
  invisible(model)
}

#' @rdname R2_model
#' @export
print.R2_model <- function(x, ...){

  check_R2_model(x, "x")
  cat("R-squared budget model\n")
  cat("  law:           ", x$law, "\n", sep = "")
  cat("  convention:    ", x$convention, "\n", sep = "")
  cat("  concentration: ", x$concentration, "\n", sep = "")
  cat("  sigma:         ", if(is.character(x$sigma)) paste0("'", x$sigma, "'") else format(x$sigma), "\n", sep = "")
  if(!is.null(.bt_R2_weights_name(x))){
    cat("  weights:       '", .bt_R2_weights_name(x), "' (a row of weight w counts as w observations)\n", sep = "")
  }
  cat("  contrast:      ", x$contrast, " (factor terms only)\n", sep = "")
  invisible(x)
}

#' @title Dirichlet allocation of an R-squared budget
#'
#' @description \code{R2_dirichlet()} specifies the Dirichlet allocation of a
#' [prior_R2()] budget over its terms, with one concentration per term.
#'
#' @param alpha \code{NULL} (default) for the flat allocation (concentration 1
#' for every term, sized when the budget binds its terms); a single value for
#' a symmetric allocation; a vector named by the terms of the budget, which it
#' must cover exactly; or an unnamed vector in the order of the explicit
#' \code{terms} of the budget. A budget of one term takes a single value, its
#' term's concentration (which the linked convention and the kernel laws
#' use). Each value must be finite and at least \code{0.01}.
#' @param x an allocation specification.
#' @param ... additional arguments, currently unused.
#'
#' @return \code{R2_dirichlet()} returns an object of class
#' \code{"R2_dirichlet"}.
#'
#' @examples
#' R2_dirichlet()                      # flat
#' R2_dirichlet(0.5)                   # symmetric, sparser allocations
#' R2_dirichlet(c(x = 1, f = 2))       # per term
#'
#' @seealso [prior_R2()], [R2_model()]
#' @export
R2_dirichlet <- function(alpha = NULL){

  if(!is.null(alpha)) .bt_R2_validated({
    check_real(alpha, "alpha", lower = 0.01, allow_bound = TRUE, check_length = 0, allow_NA = FALSE)
    if(any(!is.finite(alpha))){
      stop("The 'alpha' argument must be finite.", call. = FALSE)
    }
    labels <- names(alpha)
    if(!is.null(labels)){
      if(anyNA(labels) || any(!nzchar(trimws(labels)))){
        stop("The concentrations in 'alpha' must be all named by terms or all unnamed.", call. = FALSE)
      }
      if(anyDuplicated(.bt_R2_term_key(trimws(labels)))){
        stop("'alpha' names each term once.", call. = FALSE)
      }
    }
  })

  structure(list(alpha = alpha), class = "R2_dirichlet")
}

#' @rdname R2_dirichlet
#' @export
print.R2_dirichlet <- function(x, ...){

  alpha <- x$alpha
  cat("R-squared budget allocation: ",
    if(is.null(alpha)){
      "flat Dirichlet (concentration 1 for every term)"
    }else if(length(alpha) == 1L && is.null(names(alpha))){
      paste0("symmetric Dirichlet (concentration ", format(alpha), " for every term)")
    }else if(is.null(names(alpha))){
      paste0("Dirichlet(", paste(format(alpha), collapse = ", "), ") in the order of the terms")
    }else{
      paste0("Dirichlet(", paste0(names(alpha), " = ", format(alpha), collapse = ", "), ")")
    }, "\n", sep = "")
  invisible(x)
}

.bt_R2_check_terms <- function(terms){

  if(!is.character(terms) || length(terms) == 0L || anyNA(terms) || any(!nzchar(trimws(terms)))){
    stop("'terms' must be a character vector of the formula term labels of the budget.", call. = FALSE)
  }
  terms <- trimws(terms)
  keys <- .bt_R2_term_key(terms)
  if(anyDuplicated(keys)){
    stop("'terms' names each formula term once; duplicated: ",
         paste0("'", terms[duplicated(keys)], "'", collapse = ", "), ".", call. = FALSE)
  }
  if(any(grepl("intercept", terms, fixed = TRUE))){
    stop("The intercept cannot be part of an R-squared budget.", call. = FALSE)
  }

  terms
}

# The Beta shapes of the total prior and, for a spike-and-slab total, the law
# of its inclusion probability.
.bt_R2_check_total <- function(total){

  if(is.prior(total) && is.prior.spike_and_slab(total)){
    shapes <- .bt_R2_check_beta_total(.get_spike_and_slab_variable(total))
    inclusion <- .bt_R2_probability_law(.get_spike_and_slab_inclusion(total),
      "The inclusion prior of the spike-and-slab 'total'")
    return(list(a = shapes[["a"]], b = shapes[["b"]], inclusion = inclusion))
  }
  if(is.prior(total) && is.prior.mixture(total)){
    stop("'total' must be a Beta prior or a spike-and-slab prior with a Beta slab, ",
         "prior_spike_and_slab(prior(\"beta\", ...)); other mixtures are not supported.", call. = FALSE)
  }
  shapes <- .bt_R2_check_beta_total(total)

  list(a = shapes[["a"]], b = shapes[["b"]], inclusion = NULL)
}

.bt_R2_check_beta_total <- function(total){

  if(!is.prior(total) || !identical(total[["distribution"]], "beta") || !is.prior.simple(total)){
    stop("'total' must be a Beta prior on the total R-squared, prior(\"beta\", list(alpha = a, beta = b)).", call. = FALSE)
  }
  if(.is_prior_expression(total)){
    stop("The Beta prior 'total' must have numeric shapes; expressions are not supported.", call. = FALSE)
  }
  truncation <- unname(unlist(total[["truncation"]]))
  if(length(truncation) != 2L || !identical(as.numeric(truncation), c(0, 1))){
    stop("The Beta prior 'total' cannot be truncated.", call. = FALSE)
  }

  a <- unname(total$parameters[["alpha"]])
  b <- unname(total$parameters[["beta"]])
  .bt_R2_check_beta_sum(a, b, "'total'")
  c(a = a, b = b)
}

# The law of an inclusion probability: a fixed probability in (0, 1) (a spike
# prior) or a Beta prior, whose mean is its marginal inclusion probability.
# The law carries the pair of the marginal inclusion probability 'p' and its
# complement 'q', each by its own closed form (a / (a + b) and b / (a + b); a
# point p gives p and 1 - p, exact as far as p is): q is never recomputed as
# 1 - p, which loses the digits of a small complement to the rounding of p.
# (Binding refuses a complement below 1e-10, .bt_R2_check_exclusion().)
.bt_R2_probability_law <- function(prior, what){

  if(!is.prior(prior) || is.prior.mixture(prior) || !is.prior.simple(prior) || .is_prior_expression(prior)){
    stop(what, " must be a probability prior: prior(\"spike\", list(p)) or prior(\"beta\", list(a, b)).", call. = FALSE)
  }
  if(is.prior.point(prior)){
    p <- unname(prior$parameters[["location"]])
    if(!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1){
      stop(what, " must be a probability strictly between 0 and 1 (a term that is always included takes no gate).",
           call. = FALSE)
    }
    return(list(type = "spike", p = p, q = 1 - p))
  }
  if(!identical(prior[["distribution"]], "beta") ||
     !identical(as.numeric(unname(unlist(prior[["truncation"]]))), c(0, 1))){
    stop(what, " must be a probability prior: prior(\"spike\", list(p)) or an untruncated prior(\"beta\", list(a, b)).",
         call. = FALSE)
  }
  a <- unname(prior$parameters[["alpha"]])
  b <- unname(prior$parameters[["beta"]])
  .bt_R2_check_beta_sum(a, b, what)

  list(type = "beta", a = a, b = b, p = a / (a + b), q = b / (a + b))
}

# The shapes of a Beta law of a budget enter its laws through their sum (the
# gate probabilities, the moments): it must be a finite double.
.bt_R2_check_beta_sum <- function(a, b, what){
  if(is.numeric(a) && is.numeric(b) && length(a) == 1L && length(b) == 1L && !is.finite(a + b + 1)){
    stop(what, " has Beta shapes whose sum exceeds the double range.", call. = FALSE)
  }
  invisible(TRUE)
}

# The inclusion gates of the budget terms: NULL (no gates), one probability
# law for every term ("common": a fixed probability, or a shared Beta rate
# that makes the model prior beta-binomial), or per-term laws ("terms":
# independent gates with their marginal probabilities; terms not listed are
# always included).
.bt_R2_check_inclusion <- function(inclusion, terms, split = FALSE){

  if(is.null(inclusion)){
    return(NULL)
  }
  if(is.prior(inclusion)){
    return(list(form = "common", law = .bt_R2_probability_law(inclusion, "'inclusion'")))
  }
  if(!is.list(inclusion) || length(inclusion) == 0L || is.null(names(inclusion)) ||
     anyNA(names(inclusion)) || any(!nzchar(trimws(names(inclusion))))){
    stop("'inclusion' must be NULL, one probability prior for every term, or a list of probability priors ",
         "named by the term labels.", call. = FALSE)
  }
  if(split){
    return(.bt_R2_split_inclusion(inclusion, terms))
  }
  keys <- .bt_R2_term_key(trimws(names(inclusion)))
  if(anyDuplicated(keys)){
    stop("'inclusion' names each term once; duplicated: ",
         paste0("'", names(inclusion)[duplicated(keys)], "'", collapse = ", "), ".", call. = FALSE)
  }
  # without explicit terms the names are checked when the budget binds
  if(is.null(terms)){
    for(i in seq_along(inclusion)){
      .bt_R2_probability_law(inclusion[[i]], paste0("The inclusion prior of '", names(inclusion)[[i]], "'"))
    }
    return(invisible(NULL))
  }
  position <- match(keys, .bt_R2_term_key(terms))
  if(anyNA(position)){
    .bt_R2_stop(paste0("'inclusion' names terms that are not terms of the budget: ",
         paste0("'", names(inclusion)[is.na(position)], "'", collapse = ", "), "."))
  }
  laws <- lapply(seq_along(inclusion), function(i){
    .bt_R2_probability_law(inclusion[[i]], paste0("The inclusion prior of '", terms[[position[[i]]]], "'"))
  })
  names(laws) <- terms[position]

  list(form = "terms", laws = laws[terms[sort(position)]])
}

# The allocation of a budget is an R2_dirichlet() specification.
.bt_R2_check_allocation_spec <- function(allocation){

  if(!inherits(allocation, "R2_dirichlet")){
    stop("'allocation' must be an allocation from 'R2_dirichlet()' (e.g., R2_dirichlet(c(x = 1, f = 2))); ",
         "prior(\"dirichlet\", ...) is not accepted for a budget.", call. = FALSE)
  }
  invisible(allocation)
}

# The concentrations of the allocation of a budget, one per term: flat for
# NULL, a single value for every term, per-term values matched by name (they
# must cover the terms exactly), or values in the order of explicit terms
# ('positional').
.bt_R2_allocation_alpha <- function(allocation, terms, positional = TRUE, extra_names = FALSE){

  alpha <- allocation$alpha
  if(is.null(alpha)){
    return(rep(1, length(terms)))
  }
  labels <- names(alpha)
  if(is.null(labels) && length(alpha) == 1L){
    return(rep(as.numeric(alpha), length(terms)))
  }
  if(!is.null(labels)){
    keys <- .bt_R2_term_key(trimws(labels))
    position <- match(.bt_R2_term_key(terms), keys)
    # a budget with a random-effect split also names its random units, which
    # are checked when the budget binds a formula (.bt_R2_random_unit_alpha())
    if((!extra_names && length(keys) != length(terms)) || anyNA(position)){
      .bt_R2_stop(paste0("The concentrations of 'allocation' must be named by the terms of the budget, each once; ",
        "terms: ", paste0("'", terms, "'", collapse = ", "), "; names: ",
        paste0("'", labels, "'", collapse = ", "), "."))
    }
    return(as.numeric(alpha[position]))
  }
  if(!positional){
    .bt_R2_stop(paste0("Unnamed concentrations of 'allocation' need the explicit 'terms' of the budget; ",
      "name them by the terms (", paste0("'", terms, "'", collapse = ", "), ") or give one value for every term."))
  }
  if(length(alpha) != length(terms)){
    .bt_R2_stop(paste0("'allocation' has ", length(alpha), " concentrations, but 'terms' has ",
      length(terms), " term(s)."))
  }

  as.numeric(alpha)
}

# The action of a budget on the units that a model lacks (prior_R2()).
.bt_R2_check_gate_action <- function(gate_action){

  if(identical(gate_action, .bt_R2_gate_actions)){
    return(.bt_R2_gate_actions[[1L]])
  }
  check_char(gate_action, "gate_action", allow_values = .bt_R2_gate_actions, allow_NA = FALSE)

  gate_action
}

# A positional call of an earlier signature of prior_R2() (BayesTools 0.5.0:
# terms, total, allocation, inclusion, model; then ..., inclusion, dilution,
# model) passes its model specification or its dilution to 'gate_action' or
# 'dilution': say so instead of a type error of the argument.
.bt_R2_check_argument_order <- function(gate_action, dilution){

  argument <- if(inherits(gate_action, "R2_model")) "gate_action" else if(inherits(dilution, "R2_model")) "dilution"
  if(!is.null(argument)){
    .bt_R2_stop(paste0(
      "An R2_model() specification was passed to '", argument, "': prior_R2() takes 'gate_action' and 'dilution' ",
      "before 'model'. Pass 'model =' by name."))
  }
  if(is.numeric(gate_action)){
    .bt_R2_stop(paste0(
      "A number was passed to 'gate_action': prior_R2() takes 'gate_action' before 'dilution'. ",
      "Pass 'dilution =' by name."))
  }

  invisible(TRUE)
}

# The action of a budget, its bound core or a term prior's budget: a budget
# or saved fit without the field predates the option and redistributes.
.bt_R2_gate_action <- function(x){

  gate_action <- x$gate_action
  if(is.null(gate_action)) "redistribute" else gate_action
}

.bt_R2_removes <- function(x){
  identical(.bt_R2_gate_action(x), "remove")
}

# Under "remove" a model with fewer units keeps the prior of the full model:
# a convention or concentration that derives another prior for it has no
# defined meaning when such a model can occur ('reason').
.bt_R2_check_gate_action_model <- function(gate_action, model, reason, name = NULL){

  if(!identical(gate_action, "remove")){
    return(invisible(TRUE))
  }
  convention    <- !identical(model$convention, "common")
  concentration <- !identical(model$concentration, "inherited")
  if(!convention && !concentration){
    return(invisible(TRUE))
  }
  arguments <- c(
    if(convention) paste0("convention = '", model$convention, "'"),
    if(concentration) paste0("concentration = '", model$concentration, "'"))
  # 'fixed_total' rescales the concentrations of the units of every model; under
  # the kernel laws, whose units are the coded coefficients, also of the full model
  effects <- c(
    if(convention) "derives the prior of a model with fewer terms",
    if(concentration) paste0("rescales the concentrations of the allocation units of a model (under the kernel ",
                             "laws, whose units are coded coefficients, also of the full model)"))
  keeps <- if(concentration){
    "keeps the prior of the full model with the declared concentrations of the allocation in every model"
  }else{
    "keeps the prior of the full model in every model"
  }
  .bt_R2_stop(paste0(
    "R2_model(", paste(arguments, collapse = ", "), ") ", paste(effects, collapse = " and "), ", but ",
    "gate_action = 'remove' ", keeps, ", and ", reason,
    if(!is.null(name)) paste0(" (budget '", name, "')"), ". Use R2_model(convention = 'common', ",
    "concentration = 'inherited') (the defaults) or prior_R2(gate_action = 'redistribute')."),
    class = c("BayesTools_R2_gate_action_conflict", "BayesTools_R2_invalid"))
}

# The first shape of a linked total equals the total concentration of the
# full candidate model.
.bt_R2_check_linked_shape <- function(budget, A){

  if(abs(budget$a - A) > sqrt(.Machine$double.eps) * max(1, A)){
    .bt_R2_stop(paste0(
      "With convention = \"linked\", the first shape of 'total' must equal the total concentration of the full model, ",
      as.character(A), " for this budget",
      if(!is.null(budget$name)) paste0(" '", budget$name, "'"),
      "; use total = prior(\"beta\", list(alpha = ", as.character(A), ", beta = ", as.character(budget$b), "))."))
  }
  invisible(TRUE)
}

#' @export
print.BayesTools_R2_budget <- function(x, ...){

  law_label <- switch(
    x$law,
    exact   = "exact allocation",
    normal  = "normal kernel (R2D2M2)",
    laplace = "Laplace kernel (R2D2)"
  )
  total <- if(is.null(x$source)){
    print(prior("beta", list(alpha = x$a, beta = x$b)), silent = TRUE)
  }else{
    paste0("the square of the model parameter '", x$source$name, "', an SD with its own prior (no R-squared)")
  }
  law_text <- function(law){
    if(identical(law$type, "spike")) format(law$p) else paste0("Beta(", format(law$a), ", ", format(law$b), ")")
  }
  # under "remove" the Beta law is that of the full-model total; a model that
  # lacks some terms realizes a smaller total (r S / (1 - r + r S))
  total_rule <- switch(
    x$convention,
    common       = if(.bt_R2_removes(x)) "of the full model, kept in every model" else "in every model",
    linked       = paste0("in the full model; Beta(A_M, ", format(x$b), ") in a model with retained concentration A_M"),
    conditioning = "in the full model; a - A and a + b kept in every model"
  )
  allocation <- if(!is.null(x$alpha)){
    paste0("Dirichlet(", paste(format(x$alpha), collapse = ", "), ")")
  }else if(is.null(x$allocation$alpha)){
    "flat Dirichlet"
  }else if(length(x$allocation$alpha) == 1L && is.null(names(x$allocation$alpha))){
    paste0("symmetric Dirichlet(", format(x$allocation$alpha), ")")
  }else{
    paste0("Dirichlet(", paste0(names(x$allocation$alpha), " = ", format(x$allocation$alpha), collapse = ", "), ")")
  }
  allocation_rule <- if(identical(x$concentration, "fixed_total")){
    paste0("retained concentrations rescaled to sum to ",
           if(is.null(x$alpha)) "their full-model total" else format(sum(x$alpha)), " in every model")
  }else{
    "retained terms keep their concentrations"
  }
  if(!identical(x$law, "exact")){
    allocation_rule <- paste0(allocation_rule, "; each coded coefficient has its term's concentration")
  }
  scaled <- if(is.null(x$random)) "coefficients" else "coefficients and random-effect SDs"
  scale <- if(!is.null(x$source)){
    paste0(scaled, " in units of '", x$source$name, "'")
  }else if(is.character(x$sigma)){
    paste0(scaled, " in units of '", x$sigma, "'")
  }else{
    paste0(scaled, " in units of a fixed residual SD of ", format(x$sigma))
  }

  cat("R-squared budget prior", if(!is.null(x$name)) paste0(" '", x$name, "'"), " (", law_label, ")\n", sep = "")
  cat("  terms:      ", if(is.null(x$terms)){
    "every formula term without its own prior (resolved when the formula binds the budget)"
  }else{
    paste0(paste(x$terms, collapse = ", "), if(isTRUE(x$implicit)) " (resolved from the formula)")
  }, "\n", sep = "")
  cat("  total:      ", total, if(is.null(x$source)) paste0(" ", total_rule), "\n", sep = "")
  if(!is.null(x$total_inclusion)){
    cat("  spike:      zero signal in the budget with probability ",
      if(identical(x$total_inclusion$type, "spike")) format(.bt_R2_law_q(x$total_inclusion)) else
        paste0("1 - ", law_text(x$total_inclusion), " (marginally ", format(.bt_R2_law_q(x$total_inclusion)), ")"),
      "\n", sep = "")
  }
  # with a positive 'dilution' the declared inclusion probabilities are the
  # base law that the formula design tilts
  diluted <- .bt_R2_budget_dilution(x) > 0
  base <- if(diluted) "base law: " else ""
  if(!is.null(x$inclusion)){
    gates <- if(identical(x$inclusion$form, "common")){
      if(identical(x$inclusion$law$type, "spike")){
        paste0("every term with probability ", format(x$inclusion$law$p))
      }else{
        paste0("every term with a shared rate ~ ", law_text(x$inclusion$law), " (beta-binomial model prior)")
      }
    }else{
      paste0(paste0(names(x$inclusion$laws), ": ", vapply(x$inclusion$laws, law_text, character(1)), collapse = ", "),
        if(length(x$inclusion$laws) < length(x$terms)) "; other terms always included")
    }
    cat("  inclusion:  ", base, gates, "\n", sep = "")
  }else if(is.list(x$inclusion_spec) && !is.prior(x$inclusion_spec)){
    laws <- if(!is.null(x$random)){
      .bt_R2_split_inclusion(x$inclusion_spec, NULL)$laws
    }else lapply(seq_along(x$inclusion_spec), function(i){
      .bt_R2_probability_law(x$inclusion_spec[[i]], "'inclusion'")
    })
    cat("  inclusion:  ", base, paste0(names(x$inclusion_spec), ": ", vapply(laws, law_text, character(1)), collapse = ", "),
        " (terms matched when the formula binds the budget)\n", sep = "")
  }else if(is.prior(x$inclusion_spec)){
    law <- .bt_R2_probability_law(x$inclusion_spec, "'inclusion'")
    cat("  inclusion:  ", base, "every term with ", if(identical(law$type, "spike")) paste0("probability ", format(law$p)) else
      paste0("a shared rate ~ ", law_text(law), " (beta-binomial model prior)"), "\n", sep = "")
  }
  if(diluted){
    cat("  dilution:   ", format(.bt_R2_budget_dilution(x)),
        " (the base law is tilted by the redundancy of the selected design blocks; see ?prior_R2)\n", sep = "")
  }
  if(is.null(x$terms) || length(x$terms) > 1L){
    cat("  allocation: ", allocation, ", ", allocation_rule, "\n", sep = "")
  }else{
    cat("  allocation: concentration ", format(x$alpha), " of the single term",
        if(!identical(x$law, "exact")){
          if(identical(x$concentration, "fixed_total")) " (shared by its coded coefficients under the kernel laws)" else
            " (of each coded coefficient under the kernel laws)"
        }, "\n", sep = "")
  }
  cat("  gate action: ", if(.bt_R2_removes(x)){
    "remove (a model without some terms keeps the prior of the full model; their shares are not allocated)"
  }else{
    "redistribute (a model without some terms redistributes their shares over its terms)"
  }, "\n", sep = "")
  if(!is.null(x$random)){
    cat("  random:     the random intercept and random slopes are units of the allocation\n", sep = "")
    cat("  fixed share: ", .bt_R2_fixed_share_text(x$random$fixed_share), "\n", sep = "")
    cat("  weights:    ", .bt_R2_random_weights_text(x$random$weights), "\n", sep = "")
  }
  cat("  scale:      ", scale, "\n", sep = "")
  if(!is.null(.bt_R2_weights_name(x))){
    cat("  row weights: column '", .bt_R2_weights_name(x), "' of the formula data (a row of weight w counts as ",
        "w observations)\n", sep = "")
  }
  cat("  contrast:   ", x$contrast, " (factor terms only)\n", sep = "")
  invisible(x)
}

#' @title Check whether an object is an R-squared budget or an R2 term prior
#'
#' @param x an object.
#' @return \code{is.prior.R2} returns \code{TRUE} for the term priors that
#' \code{JAGS_formula()} binds from a [prior_R2()] budget, and
#' \code{is.R2_budget} for budgets created by [prior_R2()].
#' @export
is.prior.R2 <- function(x){
  inherits(x, "prior.R2")
}
#' @rdname is.prior.R2
#' @export
is.R2_budget <- function(x){
  inherits(x, "BayesTools_R2_budget")
}

.bt_R2_stop <- function(message, class = "BayesTools_R2_invalid"){
  stop(structure(list(message = message, call = NULL),
    class = unique(c(class, "BayesTools_R2_condition", "error", "condition"))))
}

# Evaluates the validation 'expr' of a budget specification so that every
# invalid input stops with BayesTools_R2_invalid: plain errors of the shared
# argument checks keep their message; classed conditions pass unchanged.
.bt_R2_validated <- function(expr){
  tryCatch(expr, error = function(condition){
    if(!identical(class(condition), c("simpleError", "error", "condition"))){
      stop(condition)
    }
    .bt_R2_stop(conditionMessage(condition))
  })
}

# A coefficient state outside the support of the budget (a total outside
# [0, 1) or invalid allocation coordinates): bridge sampling treats it as a
# state of zero density.
.bt_R2_stop_state <- function(message){
  .bt_R2_stop(message, class = c("BayesTools_R2_invalid_state", "BayesTools_marglik_out_of_support"))
}

.bt_R2_unavailable <- function(message, class = NULL){
  .bt_R2_stop(message, class = c(class, "BayesTools_R2_unavailable"))
}

# Canonical key of a term label: components sorted, so that 'f:x' and 'x:f'
# name the same term.
.bt_R2_term_key <- function(labels){

  labels <- gsub("__xXx__", ":", labels, fixed = TRUE)
  if(any(grepl("(", labels, fixed = TRUE))) labels <- .bt_inline_names(labels)
  vapply(labels, function(label){
    paste(sort(trimws(strsplit(label, ":", fixed = TRUE)[[1]])), collapse = ":")
  }, character(1), USE.NAMES = FALSE)
}

.bt_R2_direction_name <- function(coefficient_name){
  paste0("prior_par_z_", coefficient_name)
}

# ---------------------------------------------------------------------------
# Formula binding

# Suffixes of the nodes generated for budgets and other priors, which a budget
# name cannot end in.
.bt_R2_generated_suffixes <- c("_ordered", "_indicator", "_inclusion", "_variable", "_allocation",
                               "_gate", "_open", "_rate", "_rate_u")

# The full-model total node <name>_full that a core under gate_action =
# "remove" emits is checked where it is emitted (.bt_R2_check_full_node()):
# a name that clashes with it is reserved only for such a budget.
.bt_R2_full_suffix <- "_full"

# The node <name>_full of the budget 'budget' (emitted by its core under
# "remove") must not name a formula term ('model_terms') or another budget of
# the formula ('budgets'). A term that a budget declares but the formula lacks
# has no node, so it does not clash.
.bt_R2_check_full_node <- function(budget, budgets, model_terms){

  full <- paste0(budget$name, .bt_R2_full_suffix)
  budget_names <- vapply(budgets, `[[`, character(1), "name")
  if(.bt_R2_term_key(full) %in% .bt_R2_term_key(model_terms)){
    .bt_R2_stop(paste0("The nodes of the R-squared budget '", budget$name, "' would be named like the formula term '",
      full, "' (the full-model R-squared under gate_action = 'remove'); rename the budget."))
  }
  if(full %in% budget_names){
    .bt_R2_stop(paste0("The nodes of the R-squared budget '", budget$name, "' would be named like the R-squared budget '",
      full, "' (the full-model R-squared under gate_action = 'remove'); rename one of the budgets."))
  }

  invisible(TRUE)
}

# The entries of a formula prior list that are R-squared budgets.
.bt_R2_budget_entries <- function(prior_list){

  bound <- function(prior){
    is.prior.R2(prior) || !is.null(attr(prior, "R2_budget", exact = TRUE)) ||
      (is.prior.mixture(prior) && any(vapply(prior, bound, logical(1))))
  }
  if(any(vapply(prior_list, bound, logical(1)))){
    .bt_R2_stop(paste0("A previously bound R-squared prior cannot be supplied to a new formula. ",
      "Supply the original named 'prior_R2()' budget and let the formula bind its terms."))
  }
  vapply(prior_list, is.R2_budget, logical(1))
}

# The budgets of a formula prior list ('entries', the entries that are
# budgets), each named by its entry (NULL when there are none). An entry name
# names the budget's nodes, so it must be a JAGS node name that is neither a
# formula term nor a term of a budget. A budget without terms (at most one)
# takes every fixed-effect term of the formula that has no prior of its own in
# 'prior_list' (a point prior at zero keeps the term in the budget, excluded
# from the model) and that no other budget names.
.bt_R2_formula_budgets <- function(entries, model_terms, prior_list = list(), random_effects = FALSE){

  if(length(entries) == 0L){
    return(NULL)
  }
  budget_names <- names(entries)
  if(is.null(budget_names) || anyNA(budget_names) || any(!nzchar(budget_names))){
    .bt_R2_stop("An R-squared budget must be a named entry of the formula prior list; the name names the budget.")
  }
  if(anyDuplicated(budget_names)){
    .bt_R2_stop(paste0("The R-squared budgets of a formula need distinct names; duplicated: ",
      paste0("'", unique(budget_names[duplicated(budget_names)]), "'", collapse = ", "), "."))
  }
  implicit <- budget_names[vapply(entries, function(budget) is.null(budget$terms), logical(1))]
  if(length(implicit) > 1L){
    .bt_R2_stop(paste0("At most one R-squared budget of a formula can take the formula's terms without 'terms'; ",
      "name the terms of the budgets ", paste0("'", implicit, "'", collapse = ", "), "."))
  }
  if(length(implicit) == 1L){
    claimed <- unlist(lapply(entries[setdiff(budget_names, implicit)], function(budget) .bt_R2_term_key(budget$terms)))
    candidates <- setdiff(model_terms, "intercept")
    own <- vapply(candidates, function(term){
      term %in% names(prior_list) && !.bt_R2_is_exclusion_prior(prior_list[[term]])
    }, logical(1))
    terms <- candidates[!own & !.bt_R2_term_key(candidates) %in% claimed]
    # a budget that owns the random effects of the formula keeps its random
    # units without fixed-effect terms
    if(length(terms) == 0L && !(isTRUE(random_effects) && !is.null(entries[[implicit]]$random))){
      .bt_R2_stop(paste0("The R-squared budget '", implicit, "' has no terms: every term of the formula has its own ",
        "prior or belongs to another budget."))
    }
    budget <- entries[[implicit]]
    budget$name <- implicit
    entries[[implicit]] <- .bt_R2_resolve_budget(budget, gsub("__xXx__", ":", terms, fixed = TRUE))
  }
  term_keys <- unlist(lapply(entries, function(budget) .bt_R2_term_key(budget$terms)))
  if(anyDuplicated(term_keys)){
    .bt_R2_stop(paste0("A formula term can belong to only one R-squared budget; repeated: ",
      paste0("'", unique(term_keys[duplicated(term_keys)]), "'", collapse = ", "), "."))
  }
  term_names <- c(.bt_R2_term_key(model_terms), term_keys)
  for(name in budget_names){
    tryCatch(.bt_check_jags_node_name(name, "name"), error = function(e){
      .bt_R2_stop(paste0("The name of the R-squared budget '", name, "' must be a valid JAGS node name: ",
        conditionMessage(e)))
    })
    if(grepl("intercept", name, fixed = TRUE)){
      .bt_R2_stop(paste0("The name of the R-squared budget '", name, "' cannot contain 'intercept'."))
    }
    # the suffixes of the nodes that BayesTools generates for other priors
    # (ordered totals and allocations, mixture indicators, allocations) and
    # for gated budgets (gates, open flags, the shared inclusion rate)
    reserved <- .bt_R2_generated_suffixes
    if(any(endsWith(name, reserved))){
      .bt_R2_stop(paste0("The name of the R-squared budget '", name, "' cannot end in ",
        paste0("'", reserved, "'", collapse = ", "), ", which name generated nodes."))
    }
    if(.bt_R2_term_key(name) %in% term_names){
      .bt_R2_stop(paste0("The R-squared budget '", name, "' is named like a formula term; ",
        "a budget is an entry of the formula prior list under a name that is not a term."))
    }
    generated <- paste0(name, .bt_R2_generated_suffixes)
    if(any(.bt_R2_term_key(generated) %in% term_names)){
      .bt_R2_stop(paste0("The nodes of the R-squared budget '", name, "' would be named like the formula term '",
        generated[.bt_R2_term_key(generated) %in% term_names][1L], "'; rename the budget."))
    }
  }
  budgets <- entries
  for(name in budget_names){
    budgets[[name]]$name <- name
  }

  budgets
}

.bt_R2_is_exclusion_prior <- function(prior){

  if(is.prior.none(prior)){
    return(TRUE)
  }
  location <- prior$parameters[["location"]]
  is.prior.point(prior) && !.is_prior_expression(prior) && is.numeric(location) &&
    length(location) >= 1L && all(location == 0)
}

# An excluded factor term of a budget is coded by the budget's contrast: a
# plain point prior at zero or prior_none() on it becomes the zero spike of
# prior_factor() in that contrast (.bt_formula_zero_factor_prior()), which
# keeps its model weight and, as BayesTools 0.5.0 did, none of its other
# attributes (such as 'multiply_by').
.bt_R2_exclusion_prior <- function(prior, budget, type){

  if(!identical(type, "factor") || !.bt_formula_is_plain_zero_prior(prior)){
    return(prior)
  }
  .bt_formula_zero_factor_prior(prior, budget$contrast, keep_metadata = FALSE)
}

# Assigns the formula terms to the budgets. Retained budget terms get an
# unbound R2 term prior in 'prior_list' (so that defaults do not fill them);
# terms with a point prior at zero stay excluded.
.bt_R2_assign_terms <- function(budgets, prior_list, model_terms, model_terms_type){

  terms <- setdiff(model_terms, "intercept")
  term_keys <- .bt_R2_term_key(terms)
  for(budget in budgets){
    budget_keys <- .bt_R2_term_key(budget$terms)
    for(i in which(term_keys %in% budget_keys)){
      term <- terms[[i]]
      declared <- budget$terms[match(term_keys[[i]], budget_keys)]
      if(term %in% names(prior_list)){
        if(.bt_R2_is_exclusion_prior(prior_list[[term]])){
          prior_list[[term]] <- .bt_R2_exclusion_prior(prior_list[[term]], budget, model_terms_type[[term]])
          next
        }
        .bt_R2_stop(paste0("The formula term '", term, "' belongs to the R-squared budget '", budget$name,
          "' and cannot have its own prior. Remove its prior, or give it a point prior at zero ",
          "(prior(\"spike\", list(0)) or prior_none()) to exclude it from the model and the budget."))
      }
      prior_list[[term]] <- .bt_R2_term_stub(budget, term, declared, model_terms_type[[term]])
    }
  }
  prior_list
}

.bt_R2_term_stub <- function(budget, term, declared, type){

  # the range of the start of the total sets an initial value only, on the
  # total's own entry (.bt_R2_bind_formula()): the terms do not carry it
  budget$total_init_range <- NULL
  output <- list(
    distribution = "R2",
    parameters   = list(),
    truncation   = list(lower = -Inf, upper = Inf),
    budget       = budget,
    term         = term,
    declared     = declared,
    alpha        = unname(budget$alpha[[declared]]),
    law          = budget$law,
    bound        = FALSE,
    prior_weights = 1
  )
  # Like ordered priors, R2 term priors carry the classes of the ordinary
  # priors of their term (scalar; treatment factors are scalar factor priors,
  # orthonormal and mean-difference factors vector factor priors) for the
  # consumers of term metadata (labels, coordinates, factor transforms,
  # mixing); every distribution-specific consumer dispatches on 'prior.R2'
  # first.
  class(output) <- if(identical(type, "factor")){
    c("prior", if(identical(budget$contrast, "treatment")) "prior.simple" else "prior.vector",
      "prior.factor", paste0("prior.", budget$contrast), "prior.R2")
  }else{
    c("prior", "prior.simple", "prior.R2")
  }
  # the coefficients of a budget with an external total are in the units of
  # its source (R/priors-R2-source.R)
  if(is.null(budget$source)){
    attr(output, "multiply_by") <- budget$sigma
  }else{
    output$variance_source <- .bt_R2_variance_source_parameter(budget$source$name)
  }
  output
}

# Number of design columns of every declared term of a budget in the full
# candidate model (all formula terms and all declared terms). Under declared
# coding a term's columns do not depend on the other terms: the declared
# terms that the formula omits are coded by their factors' contrasts, and the
# formula terms keep their fitted codes ('factor_codes'). Under R coding the
# full candidate formula is coded as stats::model.matrix() codes it.
.bt_R2_declared_dimensions <- function(budget, formula, data, coding = "R",
                                       factor_codes = NULL, why = NULL, alternative = NULL){

  declared <- .bt_inline_names(budget$terms)
  formula_labels <- attr(stats::terms(formula), "term.labels")
  missing <- setdiff(.bt_R2_term_key(declared), .bt_R2_term_key(formula_labels))
  full_labels <- c(formula_labels, declared[.bt_R2_term_key(declared) %in% missing])
  variables <- unique(unlist(strsplit(full_labels, ":", fixed = TRUE)))
  variables <- trimws(variables)
  if(any(grepl("BTxFORMx", variables, fixed = TRUE))){
    data <- .bt_inline_candidate_data(data, variables)
  }
  if(any(!variables %in% colnames(data))){
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' ",
      if(is.null(why)) paste0("uses the '", budget$convention, "' convention with a kernel law") else why,
      ", which needs the dimensions of all its terms; the data lack ",
      paste0("'", setdiff(variables, colnames(data)), "'", collapse = ", "), ".",
      if(!is.null(alternative)) paste0(" Supply these variables in 'data', or ", alternative, ".")))
  }
  full_formula <- stats::reformulate(full_labels)
  model_matrix <- .bt_R2_candidate_design(budget, full_formula, data, why, alternative = alternative, build = function(){
    model_frame <- stats::model.frame(full_formula, data = data, na.action = stats::na.pass)
    codes <- NULL
    if(identical(coding, "declared")){
      codes <- .bt_formula_declared_codes(attr(stats::terms(full_formula), "factors"))
      if(is.matrix(codes) && is.matrix(factor_codes)){
        fitted_terms <- intersect(colnames(codes), colnames(factor_codes))
        fitted_rows <- intersect(rownames(codes), rownames(factor_codes))
        codes[fitted_rows, fitted_terms] <- factor_codes[fitted_rows, fitted_terms]
      }
    }
    # the package resolves its own contrast functions (namespace-only callers)
    .bt_coded_model_matrix(model_frame, codes)
  }, terms = declared[.bt_R2_term_key(declared) %in% missing])
  assign <- attr(model_matrix, "assign")
  full_keys <- .bt_R2_term_key(attr(stats::terms(full_formula), "term.labels"))
  vapply(.bt_R2_term_key(declared), function(key){
    sum(assign == match(key, full_keys))
  }, numeric(1))
}

# A design of a candidate model of a budget, built by 'build' (the formula
# 'candidate' on 'data'): a failure of stats::model.frame() or
# stats::model.matrix() (e.g., a factor with one level) is the classed
# refusal of the budget, naming the terms 'terms' whose designs cannot be
# built on their own (or all of them), with the remedy 'alternative' to
# supplying such data.
.bt_R2_candidate_design <- function(budget, candidate, data, why, build, terms, alternative = NULL){

  tryCatch(build(), error = function(e){
    if(inherits(e, "BayesTools_R2_condition")){
      stop(e)
    }
    failing <- terms[vapply(terms, function(term){
      inherits(tryCatch(stats::model.matrix(stats::reformulate(term),
                                            stats::model.frame(stats::reformulate(term), data = data, na.action = stats::na.pass)),
                        error = identity), "error")
    }, logical(1))]
    if(length(failing) == 0L){
      failing <- terms
    }
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' ",
      if(is.null(why)) "needs the design columns of its terms" else why,
      ", but the design of the candidate model ", paste(deparse(candidate, width.cutoff = 500L), collapse = " "),
      " cannot be built for the term", if(length(failing) > 1L) "s", " ",
      paste0("'", failing, "'", collapse = ", "), " (", conditionMessage(e), "). Supply data in which ",
      if(length(failing) > 1L) "these terms have" else "this term has",
      " a design (e.g., a factor with at least two levels)", if(!is.null(alternative)) paste0(", or ", alternative), "."))
  })
}

# Under R coding stats::model.matrix() codes a factor of a term by contrasts
# when the term without that factor is in the formula, and by level
# indicators otherwise: the columns of a term depend on its margins in the
# formula. Under "remove" a retained term keeps the prior of the full
# candidate model, which is undefined when its columns in this formula differ
# from those in the full candidate model (the formula and the absent terms
# 'absent' of the budget). Each retained term ('declared', the declared
# labels) is compared on the designs of the term with its margins in either
# formula. Declared coding gives a term the same columns in every formula.
.bt_R2_check_retained_designs <- function(budget, declared, absent, formula, data, coding){

  if(identical(coding, "declared") || length(absent) == 0L){
    return(invisible(TRUE))
  }
  formula_labels <- attr(stats::terms(formula), "term.labels")
  full_labels <- c(formula_labels, absent)
  variables_of <- function(label) unique(trimws(strsplit(label, ":", fixed = TRUE)[[1L]]))
  for(term in declared){
    variables <- variables_of(term)
    margins <- function(labels){
      labels[vapply(labels, function(label){
        candidate <- variables_of(label)
        length(candidate) < length(variables) && all(candidate %in% variables)
      }, logical(1))]
    }
    columns <- function(labels){
      reduced <- stats::reformulate(c(margins(labels), term))
      X <- .bt_R2_candidate_design(budget, reduced, data, NULL, function(){
        .bt_coded_model_matrix(stats::model.frame(reduced, data = data, na.action = stats::na.pass), NULL)
      }, terms = term, alternative = "use prior_R2(gate_action = 'redistribute')")
      keys <- .bt_R2_term_key(attr(stats::terms(reduced), "term.labels"))
      X[, attr(X, "assign") == match(.bt_R2_term_key(term), keys), drop = FALSE]
    }
    here <- columns(formula_labels)
    full <- columns(full_labels)
    if(!identical(dim(here), dim(full)) || !identical(colnames(here), colnames(full)) ||
       !identical(unname(unclass(here)), unname(unclass(full)))){
      .bt_R2_stop(paste0(
        "The R-squared budget '", budget$name, "' under gate_action = 'remove' keeps the prior of the full candidate ",
        "model for its term '", term, "', but under R coding the term has ", ncol(here), " design column",
        if(ncol(here) != 1L) "s", " in this formula and ", ncol(full), " in the full candidate model",
        if(ncol(here) == ncol(full)) " (with different columns)", ", because R codes its factors by the terms ",
        "present (", paste0("'", absent, "'", collapse = ", "), " absent here). Declare the coding so that the ",
        "term has the same columns in every candidate formula (attr(formula, 'coding') <- 'declared', the ",
        "default), or use prior_R2(gate_action = 'redistribute')."),
        class = c("BayesTools_R2_coding_conflict", "BayesTools_R2_invalid"))
    }
  }

  invisible(TRUE)
}

# The declared terms of a budget that a formula neither retains ('declared',
# the declared labels of its retained terms) nor allocates as random units:
# the terms that the formula lacks or excludes by a point prior at zero.
.bt_R2_absent_terms <- function(budget, declared, random_labels){

  budget$terms[!.bt_R2_term_key(budget$terms) %in% .bt_R2_term_key(c(declared, random_labels))]
}

# The units of the absent terms 'absent' of a budget under "remove": one unit
# per term with the term's concentration, times its number of coded
# coefficients under the kernel laws (the sum of the Gamma coordinates of
# its coefficients, whose law is that of one coordinate with the summed
# concentration). A non-default convention or concentration is refused.
.bt_R2_absent_units <- function(budget, absent, formula, data, coding, factor_codes){

  reason <- paste0("this formula lacks or excludes its term", if(length(absent) > 1L) "s", " ",
                   paste0("'", absent, "'", collapse = ", "))
  .bt_R2_check_gate_action_model("remove", budget, reason, budget$name)
  position <- match(.bt_R2_term_key(absent), .bt_R2_term_key(budget$terms))
  alpha <- unname(budget$alpha[position])
  if(!identical(budget$law, "exact")){
    dims <- .bt_R2_declared_dimensions(budget, formula, data, coding, factor_codes, why = paste0(
      "keeps the share", if(length(absent) > 1L) "s", " of ", paste0("'", absent, "'", collapse = ", "),
      ", which this formula lacks or excludes, under gate_action = 'remove' with a kernel law"),
      alternative = "use prior_R2(gate_action = 'redistribute')")
    alpha <- alpha * unname(dims[position])
  }

  list(alpha = alpha, term = gsub(":", "__xXx__", absent, fixed = TRUE))
}

# Beta shapes and unit concentrations of a budget in a model with the
# retained units 'unit_alpha' (declared concentrations of the units).
.bt_R2_model_shapes <- function(budget, unit_alpha, reference_total){

  alpha_M <- if(identical(budget$concentration, "fixed_total")){
    unit_alpha * sum(budget$alpha) / sum(unit_alpha)
  }else{
    unit_alpha
  }
  A_M <- sum(alpha_M)
  # an external total has no Beta shapes (R/priors-R2-source.R)
  if(!is.null(budget$source)){
    return(list(a = NA_real_, b = NA_real_, alpha = alpha_M, A = A_M))
  }
  shapes <- switch(
    budget$convention,
    common = c(budget$a, budget$b),
    linked = c(A_M, budget$b),
    conditioning = {
      A_ref <- if(identical(budget$concentration, "fixed_total")) sum(budget$alpha) else reference_total
      c(budget$a - (A_ref - A_M), budget$b + (A_ref - A_M))
    }
  )
  if(!all(is.finite(shapes)) || any(shapes <= 0)){
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' gives the Beta shapes (",
      format(shapes[1]), ", ", format(shapes[2]), ") in this model; both must be positive. ",
      "Increase the first shape of 'total' or change the 'convention'."))
  }
  list(a = shapes[[1]], b = shapes[[2]], alpha = alpha_M, A = A_M)
}

# The Beta shapes of the smallest open configuration of a gated budget under
# the conditioning convention with inherited concentrations (NULL for the
# other conventions and a fixed total concentration): the smallest retained
# concentration is that of the ungated terms (always open) or of one gated
# term. 'budget' may be the budget or its core.
.bt_R2_gated_min_shapes <- function(budget, gates, budget_terms, unit_alpha, unit_term, unit_reference){

  if(!identical(budget$convention, "conditioning") || identical(budget$concentration, "fixed_total")){
    return(NULL)
  }
  term_alpha <- vapply(budget_terms, function(term) sum(unit_alpha[unit_term == term]), numeric(1))
  ungated <- setdiff(budget_terms, gates$gated)
  A_min <- if(length(ungated) > 0L) sum(term_alpha[ungated]) else min(term_alpha[gates$gated])
  c(budget$a - (unit_reference - A_min), budget$b + (unit_reference - A_min))
}

# Under the conditioning convention every open configuration of a gated
# budget needs a positive first shape.
.bt_R2_check_gated_shapes <- function(budget, gates, budget_terms, unit_alpha, unit_term, unit_reference){

  shapes <- .bt_R2_gated_min_shapes(budget, gates, budget_terms, unit_alpha, unit_term, unit_reference)
  if(!is.null(shapes) && shapes[[1L]] <= 0){
    .bt_R2_stop(paste0("The R-squared budget '", budget$name, "' gives a nonpositive first Beta shape (",
      format(shapes[[1L]]), ") in its smallest open configuration; ",
      "increase the first shape of 'total' or change the 'convention'."))
  }

  invisible(TRUE)
}

# Centered empirical metric of a design block: the covariance of its columns
# over the rows, weighted by 'weights' (.bt_R2_formula_weights(); NULL: every
# row once, the arithmetic of earlier versions).
.bt_R2_metric <- function(X, weights = NULL){

  X <- as.matrix(X)
  total <- if(is.null(weights)) nrow(X) else sum(weights)
  means <- if(is.null(weights)) colMeans(X) else colSums(X * weights) / total
  # a column whose values are all equal centres to exactly zero, so that it is
  # refused: its mean can round away from the value (a weighted mean, and an
  # unweighted one where sums do not run in extended precision, as on arm64)
  # (data without rows have no value to compare; their metric stays undefined
  # and is refused by the caller)
  if(nrow(X) > 0L){
    constant <- vapply(seq_len(ncol(X)), function(j) all(X[, j] == X[[1L, j]]), logical(1))
    means[constant] <- X[1L, constant]
  }
  centered <- sweep(X, 2, means, "-")
  if(is.null(weights)){
    return(crossprod(centered) / total)
  }
  crossprod(centered * sqrt(weights)) / total
}

# The weights column of an R2_model() specification or of a budget: NULL
# without weights (also for objects saved before the option).
.bt_R2_weights_name <- function(x){

  model <- if(inherits(x, "R2_model")) x else x[["model"]]
  if(is.list(model) && "weights" %in% names(model)) unname(model[["weights"]])
}

# The row weights of the budgets 'budgets' of a formula, from the formula data
# 'data' as supplied (before standardization): NULL when no budget has
# weights, when they are all equal (then every average is the unweighted
# one, computed as without weights) or when the data have no rows, otherwise
# the positive weights divided by their maximum (no average of a budget
# depends on their scale). The
# budgets of one formula must declare the same weights: they measure the
# signal over the same observations. A zero weight is refused, not dropped
# (the row still enters the caller's likelihood).
.bt_R2_formula_weights <- function(budgets, data){

  stop_weights <- function(message){
    .bt_R2_stop(message, class = c("BayesTools_R2_weights_invalid", "BayesTools_R2_invalid"))
  }
  declared <- lapply(budgets, .bt_R2_weights_name)
  if(length(unique(declared)) > 1L){
    described <- vapply(names(budgets), function(name){
      paste0("'", name, "' ", if(is.null(declared[[name]])) "without weights" else paste0("with the weights '", declared[[name]], "'"))
    }, character(1))
    stop_weights(paste0("The R-squared budgets of one formula must declare the same 'weights' in R2_model(), as they ",
      "measure the signal over the same observations; the budgets are ", paste(described, collapse = ", "), ". ",
      "Declare the same 'weights' in the R2_model() of every budget of the formula."))
  }
  column <- declared[[1L]]
  if(is.null(column)){
    return(NULL)
  }
  owner <- paste0("The weights column '", column, "' of the R-squared budget", if(length(budgets) > 1L) "s", " ",
                  paste0("'", names(budgets), "'", collapse = ", "))
  if(!column %in% colnames(data)){
    stop_weights(paste0(owner, " is missing in the formula data. Add the column to the data, or remove 'weights' ",
      "from R2_model()."))
  }
  weights <- data[[column]]
  if(!is.numeric(weights) || !is.null(dim(weights))){
    stop_weights(paste0(owner, " must be a numeric vector; it is ", if(is.factor(weights)) "a factor" else
      paste0("of class '", class(weights)[[1L]], "'"), ". Supply the weights as numbers."))
  }
  weights <- as.numeric(weights)
  invalid <- which(is.na(weights) | !is.finite(weights) | weights <= 0)
  if(length(invalid) > 0L){
    shown <- utils::head(invalid, 5L)
    stop_weights(paste0(owner, " must be positive and finite in every row; ", length(invalid), " row",
      if(length(invalid) > 1L) "s are" else " is", " not (", paste0("row ", shown, ": ", weights[shown], collapse = ", "),
      if(length(invalid) > 5L) ", ...", "). ",
      "A row with weight w counts as w observations: remove the rows that should not count from the data of the ",
      "model, or give them positive weights."))
  }
  # (zero rows: the refusal of the unweighted budget)
  if(length(weights) == 0L || all(weights == weights[[1L]])){
    return(NULL)
  }
  scaled <- weights / max(weights)
  if(any(scaled == 0)){
    stop_weights(paste0(owner, " has weights from ", format(min(weights)), " to ", format(max(weights)),
      ", a ratio that double-precision numbers cannot carry. Remove the rows with negligible weights."))
  }

  scaled
}

# Standardize as if each row appeared its declared number of times.
# The budget metric itself divides by total weight, not total weight minus one.
.bt_R2_frequency_scale <- function(x, weights, predictor, column){

  total <- sum(weights)
  if(!is.finite(total) || total <= 1){
    .bt_R2_stop(paste0("Cannot standardize predictor '", predictor, "': the sum of weights in '",
      column, "' is ", format(total), ". Supply frequencies with a finite sum greater than one or ",
      "turn off standardization for this predictor."),
      class = c("BayesTools_R2_weights_invalid", "BayesTools_R2_invalid"))
  }
  if(any(!is.finite(x))){
    .bt_R2_stop(paste0("Cannot standardize predictor '", predictor, "'. Supply finite predictor values."))
  }
  center <- if(all(x == x[[1L]])) x[[1L]] else stats::weighted.mean(x, weights)
  spread <- sqrt(sum(weights * (x - center)^2) / (total - 1))
  list(mean = center, sd = spread)
}

# Binds the R2 term stubs of a formula once its design matrix is known:
# metric, coefficient maps, budget shapes, and the injected total and
# allocation priors. Called before the prior names get the parameter prefix.
# 'multiplier_context' decides the laws of the character multipliers of the
# terms of a formula with a diluted budget
# (.bt_R2_dilution_multiplier_context()). 'weights' are the row weights of the
# budgets (.bt_R2_formula_weights(); NULL for unweighted rows), which every
# row average of a budget uses: the metric, the dilution geometry and the
# second moments of the random effects it owns.
.bt_R2_bind_formula <- function(prior_list, budgets, parameter, model_matrix,
                                terms_indexes, model_terms, formula, data,
                                coding = "R", factor_codes = NULL, multiplier_context = NULL,
                                weights = NULL){

  r2_terms <- names(prior_list)[vapply(prior_list, is.prior.R2, logical(1))]
  # the split of the budget that owns the random effects (R/priors-R2-random.R)
  random_split <- NULL
  for(budget in budgets){

    budget_terms <- r2_terms[vapply(prior_list[r2_terms], function(prior) identical(prior$budget$name, budget$name), logical(1))]
    random_labels <- .bt_R2_random_unit_labels(budget$random_tree)
    # under "remove" a budget with a total whose terms this formula all lacks
    # or excludes is the empty configuration of the budget (its units are
    # drawn and never open, its realized total is zero): bound below
    empty_remove <- .bt_R2_removes(budget) && is.null(budget$source) && length(budget$terms) > 0L
    if(length(budget_terms) == 0L && length(random_labels) == 0L){
      # the named concentrations of a split are checked also without units
      if(!is.null(budget$random)){
        .bt_R2_random_unit_alpha(budget, random_labels)
      }
      if(.bt_R2_budget_dilution(budget) > 0){
        .bt_R2_dilution_bind(budget, NULL)
      }
      # an external total under "remove" stays unbound (it defines no
      # R-squared total, and no quantity reads its unused allocation), after
      # the checks that refuse its settings when it retains a term
      if(.bt_R2_removes(budget) && !is.null(budget$source) && length(budget$terms) > 0L){
        .bt_R2_absent_units(budget, budget$terms, formula, data, coding, factor_codes)
      }
      if(!empty_remove){
        next
      }
    }
    if(any(c(budget$name, paste0(budget$name, "_allocation")) %in% names(prior_list))){
      .bt_R2_stop(paste0("The R-squared budget name '", budget$name, "' clashes with a formula term; ",
        "name the budget entry differently."))
    }
    # the terms of the budget that this formula lacks or excludes (and that
    # are no random unit): under "remove" each keeps its share of the full
    # model as a unit that is never open
    declared <- vapply(budget_terms, function(term) prior_list[[term]]$declared, character(1))
    absent <- if(.bt_R2_removes(budget)) .bt_R2_absent_terms(budget, declared, random_labels) else character()
    if(length(absent) > 0L){
      absent_units <- .bt_R2_absent_units(budget, absent, formula, data, coding, factor_codes)
      # (under R coding a retained term must keep its columns of the full
      # candidate model)
      .bt_R2_check_retained_designs(budget, unname(declared), absent, formula, data, coding)
    }
    # total concentration of the full candidate model
    if(identical(budget$law, "exact") || identical(budget$concentration, "fixed_total")){
      unit_reference <- sum(budget$alpha)
    }else if(budget$convention %in% c("conditioning", "linked")){
      dims <- .bt_R2_declared_dimensions(budget, formula, data, coding, factor_codes)
      unit_reference <- sum(budget$alpha * dims)
    }else{
      unit_reference <- NA_real_
    }
    if(identical(budget$convention, "linked")){
      .bt_R2_check_linked_shape(budget, unit_reference)
    }

    maps <- list()
    unit_alpha <- numeric()
    unit_term <- character()
    for(term in budget_terms){
      columns <- which(terms_indexes == match(term, model_terms))
      X <- model_matrix[, columns, drop = FALSE]
      metric <- .bt_R2_metric(X, weights)
      d <- ncol(X)
      label <- gsub("__xXx__", ":", term, fixed = TRUE)
      scales <- sqrt(diag(metric))
      if(any(!is.finite(scales)) || any(scales <= 0)){
        .bt_R2_stop(paste0("A design column of the R-squared budget term '", label,
          "' is constant after centering; its signal variance cannot carry a share of the budget."))
      }
      if(identical(budget$law, "exact")){
        # rank is judged on the correlation matrix, so that it does not depend
        # on the units of the predictors
        correlation <- metric / (scales %o% scales)
        R_correlation <- tryCatch(chol(correlation), error = function(e) NULL)
        if(is.null(R_correlation) || min(diag(R_correlation)) <= sqrt(.Machine$double.eps)){
          .bt_R2_stop(paste0("The design of the R-squared budget term '", label,
            "' is rank deficient after centering; the exact law needs linearly independent centered columns."))
        }
        map <- backsolve(sweep(R_correlation, 2, scales, "*"), diag(d))
        units <- 1L
      }else{
        map <- diag(1 / scales, nrow = d)
        units <- d
      }
      maps[[term]] <- list(map = map, metric = metric, d = d, units = units)
      unit_alpha <- c(unit_alpha, rep(prior_list[[term]]$alpha, units))
      unit_term <- c(unit_term, rep(term, units))
    }
    # the random intercept and the random slopes without a fixed part follow
    # the fixed-effect terms; the named concentrations of a budget with a
    # split are checked against all its units here, also when it has no
    # random units in this formula
    if(!is.null(budget$random)){
      unit_alpha <- c(unit_alpha, .bt_R2_random_unit_alpha(budget, random_labels))
      unit_term <- c(unit_term, random_labels)
    }
    if(length(absent) > 0L){
      unit_alpha <- c(unit_alpha, absent_units$alpha)
      unit_term <- c(unit_term, absent_units$term)
    }

    shapes <- .bt_R2_model_shapes(budget, unit_alpha, unit_reference)
    n_units <- length(unit_alpha)
    # the total node; a budget with an external total has none, and its
    # records and prior draws are keyed by its formula and name instead
    # (R/priors-R2-source.R)
    total_name <- if(is.null(budget$source)) paste0(parameter, "_", budget$name) else
      .bt_R2_source_budget_key(parameter, budget$name)
    allocation_name <- if(n_units > 1L) paste0(parameter, "_", budget$name, "_allocation") else NA_character_
    # A random split allocates to units, but gates their fixed and random
    # leaves separately. Resolve the tree before the gate law and keep the
    # original prior-list order for models without gates.
    leaves <- NULL
    gate_terms <- budget_terms
    gate_labels <- declared
    bound <- NULL
    if(!is.null(budget$random_tree)){
      bound <- .bt_R2_random_bind_units(prior_list, budget, parameter, unit_term)
      if(!is.null(budget$inclusion) || !is.null(budget$total_inclusion) ||
         (length(absent) > 0L && is.null(budget$source))){
        leaves <- .bt_R2_split_leaves(budget, bound$records, budget_terms, declared, unit_term)
        gate_terms <- leaves$key[leaves$active]
        gate_labels <- leaves$label[leaves$active]
      }
    }else if(!is.null(budget$random)){
      laws <- budget$inclusion$laws
      if(any(grepl("|", names(laws), fixed = TRUE))){
        .bt_R2_stop("A random inclusion leaf requires a matching random-effect block in the formula.")
      }
      if(any(vapply(laws, function(law) law$p == 0, logical(1)))){
        .bt_R2_stop("A zero inclusion probability requires a random-effect split in the formula. For a fixed-only model, exclude the term by a point prior at zero.")
      }
    }
    gates <- .bt_R2_gate_structure(budget, gate_terms, gate_labels)
    if(is.null(gates) && !is.null(leaves) && any(!leaves$active)){
      gates <- .bt_R2_gate_structure_none()
    }
    if(.bt_R2_budget_dilution(budget) > 0){
      # the table or active Gram matrix of the tilted gate law
      gates <- .bt_R2_dilution_bind(budget, gates, budget_terms, prior_list, budgets, parameter,
                                    model_matrix, terms_indexes, model_terms, multiplier_context, weights)
    }
    # under "remove" a budget with a total whose formula lacks some of its
    # terms has a core without gates and spike: its realized total reads the
    # shares of the units of the formula (an external total has no total,
    # and its allocation keeps the absent units as unused coordinates)
    if(is.null(gates) && length(absent) > 0L && is.null(budget$source)){
      gates <- .bt_R2_gate_structure_none()
    }
    # the core of such a budget under "remove" emits the node <name>_full
    if(!is.null(gates) && .bt_R2_removes(budget)){
      .bt_R2_check_full_node(budget, budgets, model_terms)
    }

    if(is.null(gates)){
      # a budget with an external total has no total entry
      # (R/priors-R2-source.R)
      if(is.null(budget$source)){
        total_prior <- prior("beta", list(alpha = shapes$a, beta = shapes$b))
        attr(total_prior, "R2_budget") <- list(name = budget$name, role = "total", law = budget$law)
        # (the action of a budget without terms of the formula, read by its
        # catalog record: the total is then also its full-model R-squared)
        if(.bt_R2_removes(budget)){
          attr(total_prior, "R2_budget")$gate_action <- "remove"
        }
        prior_list[[budget$name]] <- total_prior
      }
      if(n_units > 1L){
        allocation_prior <- .bt_R2_dirichlet_prior(shapes$alpha)
        attr(allocation_prior, "R2_budget") <- list(name = budget$name, role = "allocation", law = budget$law,
          units = .bt_R2_unit_labels(unit_term, maps))
        prior_list[[paste0(budget$name, "_allocation")]] <- allocation_prior
      }
      gating <- NULL
    }else{
      # a gated or spiked budget: one core entry emits the gates, the budget
      # indicator, the allocation and the total of the open configuration
      .bt_R2_check_gated_shapes(budget, gates, budget_terms, unit_alpha, unit_term, unit_reference)
      core <- .bt_R2_core_prior(budget, gates, parameter, gate_terms, unit_term, unit_alpha,
                                unit_reference, shapes)
      if(!is.null(leaves)){
        core$split <- .bt_R2_split_spec(core, leaves, bound$records, bound$prior_list)
      }
      attr(core, "R2_budget")$units <- .bt_R2_unit_labels(unit_term, maps)
      prior_list[[budget$name]] <- core
      nodes <- .bt_R2_core_nodes(core)
      gating <- list(
        gate_names = nodes$gates,
        # (NA: a unit of a term that the formula lacks, never open)
        unit_gate  = unname(core$term_gate[unit_term]),
        indicator  = if(!is.null(gates$spike)) nodes$indicator
      )
      # under "remove" the coefficients read the full-model total and the
      # allocation normalized over all units
      if(.bt_R2_removes(core)){
        gating$gate_action <- "remove"
      }
      if(!is.null(core$split)) gating$split <- core$split
    }

    unit_records <- NULL
    if(!is.null(budget$random_tree)){
      # the fixed shares and children weights, and the split record that the
      # blocks owned by the budget read
      entries <- setdiff(names(bound$prior_list), names(prior_list))
      prior_list[entries] <- bound$prior_list[entries]
      unit_records <- bound$records
      random_split <- .bt_R2_random_split_record(budget, parameter, unit_records, n_units, total_name, allocation_name,
                                                 weights)
      if(!is.null(gating$split)){
        random_split$split <- gating$split
        random_split$source <- .bt_R2_variance_source(gating$split$variable)
      }
    }
    # the entries of a budget with an external total record its key
    # (R/priors-R2-source.R)
    if(!is.null(budget$source)){
      for(entry in names(prior_list)){
        attribute <- attr(prior_list[[entry]], "R2_budget", exact = TRUE)
        if(identical(attribute$name, budget$name) && isTRUE(attribute$role %in% c("allocation", "fixed_share", "children"))){
          attr(prior_list[[entry]], "R2_budget")$total_name <- total_name
        }
      }
    }
    # the budget record: on the total entry, or for an external total on its
    # anchor (R/priors-R2-source.R), which then also records the source
    anchor <- if(is.null(budget$source)) budget$name else .bt_R2_source_anchor(budget, n_units, unit_records)
    if(!is.null(anchor) && (!is.null(budget$random_tree) || !is.null(budget$source))){
      budget_attribute <- attr(prior_list[[anchor]], "R2_budget", exact = TRUE)
      if(!is.null(budget$source)){
        budget_attribute$anchor <- TRUE
        budget_attribute$parameter <- parameter
        budget_attribute$source <- .bt_R2_budget_variance_source(budget, total_name)
      }
      if(!is.null(budget$random_tree)){
        budget_attribute$random <- list(
          units     = .bt_R2_unit_labels(unit_term, maps),
          n_fixed   = length(budget_terms),
          records   = unit_records,
          n_units   = n_units,
          allocation_name = allocation_name,
          sigma     = if(is.null(budget$source)) budget$sigma
        )
      }
      attr(prior_list[[anchor]], "R2_budget") <- budget_attribute
    }

    for(term in budget_terms){
      this_prior <- prior_list[[term]]
      this_prior$bound <- TRUE
      # the key of the term in the budget (and in its core) is its prior-list
      # name, with interactions encoded as in the formula prior list ("x:z"
      # is "x__xXx__z"); 'declared' keeps the label of the budget
      this_prior$term <- term
      if(is.prior.vector(this_prior)){
        this_prior$parameters <- list(K = maps[[term]]$d)
      }
      this_prior$parameter <- parameter
      this_prior$d <- maps[[term]]$d
      this_prior$map <- maps[[term]]$map
      this_prior$metric <- maps[[term]]$metric
      this_prior$units <- which(unit_term == term)
      this_prior$n_units <- n_units
      this_prior$shapes <- shapes
      this_prior$total_name <- total_name
      this_prior$allocation_name <- allocation_name
      this_prior$budget_terms <- budget_terms
      this_prior$gating <- gating
      if(!is.null(gating$split)){
        this_prior$gating$leaf <- match(term, gating$split$leaves$key)
      }
      # the core of a gated budget, for the marginal methods of the term
      this_prior$core <- if(!is.null(gating)) prior_list[[budget$name]]
      # under "remove" a term has the signal variance W phi_u of the full
      # model, W from the full-model total (and a single unit W times its
      # open flag), so that its coefficients read only primitive coordinates
      if(identical(gating$gate_action, "remove") || !is.null(gating$split)){
        this_prior$variance_source <- .bt_R2_variance_source(.bt_R2_core_nodes(this_prior$core)$variable)
      }
      # the fixed share of a term with random children (absent otherwise, so
      # that a term without one is the same object as before)
      record <- unit_records[[.bt_R2_term_key(gsub("__xXx__", ":", term, fixed = TRUE))]]
      if(!is.null(record$fixed_share_name)){
        this_prior$fixed_share_name <- record$fixed_share_name
        this_prior$fixed_share_prior <- record$fixed_share_prior
      }
      prior_list[[term]] <- this_prior
    }
    # the range of the start of the total on the entry whose node is r (the
    # total, or the core with its node '<total>_variable'), after the terms
    # copied the core, so that only this entry carries it
    # (R/JAGS-prior-inits-range.R)
    if(!is.null(budget$total_init_range) && budget$name %in% names(prior_list)){
      attr(prior_list[[budget$name]], "init_range") <- budget$total_init_range
    }
  }
  attr(prior_list, "R2_random_split") <- random_split
  prior_list
}

# The total and allocation priors that the coefficient node of a term reads.
.bt_R2_budget_prior_list <- function(prior){

  .bt_R2_require_bound(prior)
  out <- list()
  # an external total: the constant of a point source (R/priors-R2-source.R)
  source <- .bt_R2_term_variance_source(prior)
  if(identical(source$kind, "parameter")){
    out <- .bt_R2_variance_source_constants(source)
  }else{
    out[[prior$total_name]] <- prior("beta", list(alpha = prior$shapes$a, beta = prior$shapes$b))
  }
  if(prior$n_units > 1L){
    out[[prior$allocation_name]] <- .bt_R2_dirichlet_prior(prior$shapes$alpha)
  }
  if(!is.null(prior$fixed_share_name)){
    out[[prior$fixed_share_name]] <- prior$fixed_share_prior
  }
  out
}

# The Dirichlet prior of the concentrations of the units of a model: the
# declared concentrations of R2_dirichlet() are at least 0.01, but the
# rescaling of fixed_total and the kernel units can give smaller (positive)
# concentrations, which the bound allocation keeps.
.bt_R2_dirichlet_prior <- function(alpha){

  out <- prior("dirichlet", list(alpha = pmax(alpha, 0.01)))
  out$parameters$alpha <- alpha
  out
}

.bt_R2_unit_labels <- function(unit_term, maps){

  labels <- gsub("__xXx__", ":", unit_term, fixed = TRUE)
  for(term in unique(unit_term)){
    # a random unit of a split has no map and is one unit
    if(!is.null(maps[[term]]) && maps[[term]]$units > 1L){
      labels[unit_term == term] <- paste0(labels[unit_term == term], "[", seq_len(maps[[term]]$units), "]")
    }
  }
  labels
}

# The Beta total and Dirichlet allocation priors that a budget adds to a
# formula prior list (they are parameters of the formula, not terms).
.bt_R2_is_budget_prior <- function(prior){
  !is.null(attr(prior, "R2_budget", exact = TRUE)) && !is.prior.point(prior)
}

.bt_R2_require_bound <- function(prior, parameter_name = NULL){

  if(!is.prior.R2(prior) || !isTRUE(prior$bound)){
    .bt_R2_unavailable(paste0(
      "The R-squared budget prior", if(!is.null(parameter_name)) paste0(" of '", parameter_name, "'"),
      " is unavailable before JAGS_formula() binds it to a formula design."),
      class = "BayesTools_R2_unbound")
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Coordinates and JAGS syntax of a bound term

.bt_R2_coefficient_names <- function(prior, parameter_name){

  if(prior$d > 1L){
    paste0(parameter_name, "[", seq_len(prior$d), "]")
  }else{
    parameter_name
  }
}

.bt_R2_direction_coordinates <- function(prior, parameter_name){

  name <- .bt_R2_direction_name(parameter_name)
  if(prior$d > 1L){
    paste0(name, "[", seq_len(prior$d), "]")
  }else{
    name
  }
}

.bt_R2_allocation_eta_coordinates <- function(prior){

  paste0(.JAGS_prior_dirichlet_eta_name(prior$allocation_name), "[", seq_len(prior$n_units), "]")
}

.bt_dnode_R2_coefficient <- function(parameter_name, prior){

  .bt_R2_require_bound(prior, parameter_name)
  node <- .bt_deterministic_node(
    "R2_coefficient",
    parameter_name,
    .bt_R2_coefficient_names(prior, parameter_name),
    dependencies = c(
      .bt_R2_variance_source_dependencies(.bt_R2_term_variance_source(prior)),
      if(prior$n_units > 1L) .bt_R2_allocation_eta_coordinates(prior),
      if(prior$n_units > 1L || .bt_R2_single_unit_gated(prior)) c(prior$gating$gate_names, prior$gating$indicator),
      prior$fixed_share_name,
      .bt_R2_direction_coordinates(prior, parameter_name)
    ),
    parameter = parameter_name,
    spec = list(
      law             = prior$law,
      d               = prior$d,
      map             = prior$map,
      units           = prior$units,
      n_units         = prior$n_units,
      total_name      = prior$total_name,
      allocation_name = prior$allocation_name,
      directions      = .bt_R2_direction_coordinates(prior, parameter_name),
      eta             = if(prior$n_units > 1L) .bt_R2_allocation_eta_coordinates(prior) else character(),
      gating          = prior$gating,
      coefficients    = .bt_R2_coefficient_names(prior, parameter_name)
    )
  )
  # the fixed share of a term with random children (R/priors-R2-random.R)
  if(!is.null(prior$fixed_share_name)){
    node$spec$fixed_share <- prior$fixed_share_name
  }
  # the external total of a budget (R/priors-R2-source.R)
  if(!is.null(prior$variance_source)){
    node$spec$variance_source <- prior$variance_source
  }
  if(!is.null(prior$gating$split)){
    node$dependencies <- c(prior$gating$split$variable, .bt_R2_split_dependencies(prior$gating$split),
                           node$spec$directions)
  }
  node
}

.bt_dnode_R2_coefficient_emit <- function(node){

  spec <- node$spec
  # the variance of the budget (R/priors-R2-random.R), its unit's share, and
  # the fixed share of a term with random children; under "remove" the
  # variance of a unit that can close is guarded where it is closed
  # (.bt_R2_variance_guarded())
  source <- .bt_R2_term_variance_source(spec)
  share <- function(unit){
    if(!is.null(spec$gating$split)){
      return(.bt_R2_split_variance_emit(spec$gating$split, spec$gating$leaf))
    }
    variance <- .bt_R2_variance_source_emit(source,
      open = if(.bt_R2_variance_guarded(spec)) .bt_R2_unit_open_emit(spec$gating, unit) else "1")
    out <- if(spec$n_units > 1L){
      paste0(variance, " * ", spec$allocation_name, "[", unit, "]")
    }else if(.bt_R2_single_unit_gated(spec)){
      # under "remove" the full-model total times the open flag of the unit
      paste0(variance, " * ", .bt_R2_unit_open_emit(spec$gating, 1L))
    }else{
      variance
    }
    if(!is.null(spec$fixed_share)) paste0(out, " * ", spec$fixed_share) else out
  }
  z <- spec$directions
  if(identical(spec$law, "exact")){
    radius <- paste0("sqrt(", share(spec$units[1]), ")")
    if(spec$d == 1L){
      return(paste0(spec$coefficients, " <- ", radius, " * ", .JAGS_prior_number(spec$map[1, 1]),
        " * ", z, " / abs(", z, ")"))
    }
    norm <- paste0("sqrt(", paste0(z, "^2", collapse = " + "), ")")
    vapply(seq_len(spec$d), function(i){
      columns <- which(spec$map[i, ] != 0)
      combination <- paste0(vapply(columns, function(j){
        paste0(.JAGS_prior_number(spec$map[i, j]), " * ", z[j])
      }, character(1)), collapse = " + ")
      paste0(spec$coefficients[i], " <- ", radius, " * (", combination, ") / ", norm)
    }, character(1))
  }else{
    vapply(seq_len(spec$d), function(i){
      paste0(spec$coefficients[i], " <- sqrt(", share(spec$units[i]), ") * ",
        .JAGS_prior_number(spec$map[i, i]), " * ", z[i])
    }, character(1))
  }
}

# Whether the variance of the coefficients of a term (the spec of its node) is
# guarded where the term is closed: under "remove" with the total of the
# budget as the variance source, a unit that can close holds no variance while
# closed, and a total that rounds to 1 in such a draw gives zero coefficients
# (the variance ratio r / (1 - r) is not evaluated there).
.bt_R2_variance_guarded <- function(spec){
  identical(spec$gating$gate_action, "remove") && identical(.bt_R2_term_variance_source(spec)$kind, "R2_total")
}

.bt_dnode_R2_coefficient_evaluate <- function(node, lookup){

  spec <- node$spec
  if(!is.null(spec$gating$split)){
    variance <- .bt_R2_split_variance_values(spec$gating$split, spec$gating$leaf, lookup)
    if(is.null(variance) || !all(spec$directions %in% colnames(lookup$draws))) return(NULL)
    z <- lookup$draws[, spec$directions, drop = FALSE]
    values <- sqrt(variance) * ((z / sqrt(rowSums(z^2))) %*% t(spec$map))
    colnames(values) <- spec$coefficients
    return(values)
  }
  # the open flags of the units, where the coefficients read them (the guard
  # below, the allocation of a gated budget, the single unit under "remove");
  # NULL, the coefficients not recomputed, when they are not available (a
  # replay from monitored coefficients)
  needs_open <- !is.null(spec$gating) &&
    (.bt_R2_variance_guarded(spec) || spec$n_units > 1L || .bt_R2_single_unit_gated(spec))
  open_flags <- if(needs_open) .bt_R2_unit_open_values(spec$gating, lookup, lookup$n)
  if(needs_open && is.null(open_flags)){
    return(NULL)
  }
  # the variance of the budget (R/priors-R2-random.R); under "remove" a total
  # of 1 is valid where every unit of the term is closed
  # (.bt_R2_variance_guarded())
  open <- if(.bt_R2_variance_guarded(spec)){
    matrix(open_flags, nrow = lookup$n)[, spec$units, drop = FALSE]
  }
  W <- .bt_R2_variance_source_values(.bt_R2_term_variance_source(spec), lookup, open = open)
  if(is.null(W)){
    return(NULL)
  }
  fixed_share <- 1
  if(!is.null(spec$fixed_share)){
    fixed_share <- .bt_deterministic_lookup_value(lookup, spec$fixed_share)
    if(is.null(fixed_share)){
      return(NULL)
    }
    if(any(!is.finite(fixed_share)) || any(fixed_share < 0 | fixed_share > 1)){
      .bt_R2_stop_state("R-squared budget fixed shares must lie in [0, 1].")
    }
  }
  if(spec$n_units > 1L){
    # the allocation is normalized from its gamma coordinates (the declared
    # dependencies), so that a replay with changed coordinates never reads
    # stale normalized weights
    if(!all(spec$eta %in% colnames(lookup$draws))){
      return(NULL)
    }
    eta <- lookup$draws[, spec$eta, drop = FALSE]
    eta_sum <- rowSums(eta)
    if(any(!is.finite(eta)) || any(eta < 0) || any(!is.finite(eta_sum)) || any(eta_sum <= 0)){
      .bt_R2_stop_state("R-squared budget allocation gamma coordinates must be finite and nonnegative with positive row sums.")
    }
    if(!is.null(spec$gating)){
      # the allocation of a gated budget is redistributed over the open units,
      # or under "remove" keeps the normalization over all units
      open <- matrix(open_flags, nrow = lookup$n)
      eta <- open * eta
      if(!identical(spec$gating$gate_action, "remove")){
        eta_sum <- rowSums(eta)
        eta_sum[eta_sum == 0] <- 1
      }
    }
    allocation <- (eta / eta_sum)[, spec$units, drop = FALSE]
  }else if(.bt_R2_single_unit_gated(spec)){
    # under "remove" the open flag of the single unit (the full-model total
    # is the variance source)
    allocation <- matrix(open_flags, nrow = lookup$n, ncol = 1L)
  }else{
    allocation <- matrix(1, nrow = lookup$n, ncol = 1L)
  }
  if(!all(spec$directions %in% colnames(lookup$draws))){
    return(NULL)
  }
  z <- lookup$draws[, spec$directions, drop = FALSE]
  if(!is.null(spec$fixed_share)){
    allocation <- allocation * fixed_share
  }
  if(identical(spec$law, "exact")){
    norm <- sqrt(rowSums(z^2))
    direction <- z / norm
    values <- sqrt(W * allocation[, 1]) * (direction %*% t(spec$map))
  }else{
    values <- sqrt(W * allocation) * sweep(z, 2, diag(spec$map), "*")
  }
  values <- matrix(values, nrow = lookup$n, ncol = spec$d)
  values
}

.JAGS_prior.R2 <- function(prior, parameter_name){

  .bt_R2_require_bound(prior, parameter_name)
  directions <- .bt_R2_direction_coordinates(prior, parameter_name)
  kernel <- if(identical(prior$law, "laplace")){
    paste0("ddexp(0, ", .JAGS_prior_number(sqrt(2)), ")")
  }else{
    "dnorm(0, 1)"
  }
  paste0(
    paste0(directions, " ~ ", kernel, "\n", collapse = ""),
    paste0(.bt_deterministic_node_emit(.bt_dnode_R2_coefficient(parameter_name, prior)), "\n", collapse = "")
  )
}

.JAGS_init.R2 <- function(prior, parameter_name){

  .bt_R2_require_bound(prior, parameter_name)
  values <- .bt_R2_direction_rng(prior$law, prior$d)
  init <- list()
  init[[.bt_R2_direction_name(parameter_name)]] <- values
  init
}

.JAGS_monitor.R2 <- function(prior, parameter_name){

  c(parameter_name, .bt_R2_direction_name(parameter_name))
}

# Direction coordinates drawn from their prior: standard normal for the exact
# law and the normal kernel, unit-variance Laplace for the Laplace kernel.
.bt_R2_direction_rng <- function(law, n){

  if(identical(law, "laplace")){
    stats::rexp(n, rate = sqrt(2)) * sample(c(-1, 1), n, replace = TRUE)
  }else{
    stats::rnorm(n)
  }
}

# Log density of the direction coordinates of one draw.
.bt_R2_direction_lpdf <- function(law, z){

  if(identical(law, "laplace")){
    sum(log(sqrt(2) / 2) - sqrt(2) * abs(z))
  }else{
    sum(stats::dnorm(z, log = TRUE))
  }
}
