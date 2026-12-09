#' @title Fits a 'JAGS' model
#'
#' @description Compiles JAGS model syntax, data, formulas and priors into
#' a model and samples it using \pkg{rjags}.
#' @param model_syntax jags syntax for the model part
#' @param data list containing data to fit the model (not including data for the formulas)
#' @param prior_list named list of prior distribution
#' (names correspond to the parameter names) of parameters not specified within the
#' \code{formula_list}. Factor priors must carry their levels, set with
#' [prior_factor_levels()], and a mixture of publication-bias priors
#' ([prior_mixture()]) must be named \code{bias}.
#' @param formula_list named list of formulas to be added to the model
#' (names correspond to the parameter name created by each of the formula)
#' @param formula_data_list named list of data frames containing data for each formula
#' (names of the lists correspond to the parameter name created by each of the formula)
#' @param formula_prior_list named list of named lists of prior distributions
#' (names of the lists correspond to the parameter name created by each of the formula and
#' the names of the prior distribution correspond to the parameter names) of parameters specified
#' within the \code{formula}
#' @param formula_scale_list named list of named lists for standardizing continuous predictors
#' (names of the lists correspond to the parameter name created by each of the formula).
#' Each entry should be a named list where continuous predictors with \code{TRUE} values will
#' be standardized. Defaults to \code{NULL} (no standardization).
#' @param formula_random_prior_list optional named list of `prior_random()`
#' objects for random effects in `formula_list`. Required for any formula that
#' contains random effects. The SD source of a block (`random_sd_source()`) may
#' be a parameter of `prior_list` that the blocks of several formulas share, or
#' a node of another formula, such as its coefficient. An internal node of a
#' formula that the fit does not report, such as the number of its data rows,
#' as the scalar source of the blocks of several formulas is refused before
#' sampling with an error of class `BayesTools_random_sd_source_unavailable`
#' (also `BayesTools_random_effects_error`); a row-shaped source is not
#' affected. A source whose declared prior, or the component of it that a
#' generated node has, admits negative values or has a support that cannot
#' be established is refused before sampling with class
#' `BayesTools_random_sd_source_support` (see [random_sd_source()]).
#' @param formula_random_effects_compile_list optional named list of
#' `random_effects_compile()` objects controlling which formula random-effect
#' blocks are sampled and which are compiled as marginalized structural blocks.
#' Defaults to \code{NULL}, which preserves the current all-sampled behavior.
#' @param chains number of chains to be run, defaults to \code{4}
#' @param adapt length of the adaptation phase in draws per chain at the
#' thinning \code{thin}, like \code{sample}: where a sampler adapts, each
#' chain runs \code{adapt * thin} adaptation iterations (JAGS runs none for a
#' model whose samplers need no adaptation). Defaults to \code{500}. In
#' \code{JAGS_extend()}, the adaptation run when the backend builds the
#' sampler from the stored chain states (\code{adapt} times the fit's
#' \code{thin} iterations); the default \code{NULL} uses the setting of the
#' initial fit. A value supplied to \code{JAGS_extend()} applies to that call
#' only: the returned fit keeps the initial setting, which later calls without
#' \code{adapt} use again.
#' @param burnin length of burn-in in draws per chain at the thinning
#' \code{thin}, like \code{sample}: each chain runs \code{burnin * thin}
#' burn-in iterations. Defaults to \code{1000}. Its last draws are checked for
#' agreement of the chains before sampling starts, and with \code{autofit}
#' burn-in can be extended (see \code{burnin_max_Rhat} in
#' \code{autofit_control}); \code{fit$burnin} holds the burn-in that was run,
#' in draws.
#' @param sample number of draws to retain per chain, defaults to \code{4000}.
#' Each chain runs \code{sample * thin} sampling iterations.
#' @param thin thinning interval: one draw is retained every \code{thin}
#' iterations. Defaults to \code{1}. \code{adapt}, \code{burnin} and
#' \code{sample} count draws at this thinning, so a fit runs
#' \code{(adapt + burnin + sample) * thin} iterations per chain (without the
#' adaptation iterations when no sampler adapts) and its first retained draw
#' is iteration \code{(adapt + burnin) * thin + 1}. The last
#' retained draw, iteration \code{(adapt + burnin + sample - 1) * thin + 1},
#' must not be numbered beyond \code{.Machine$integer.max}. Burn-in that the
#' readiness check of automatic fitting adds counts towards \code{burnin}
#' in these positions. \code{chains},
#' \code{adapt}, \code{burnin}, \code{sample}, \code{thin} and \code{cores},
#' and \code{burnin_extend} and \code{sample_extend} of
#' \code{autofit_control}, are whole numbers:
#' \code{JAGS_fit()} and \code{JAGS_extend()} run a value accepted within a
#' small tolerance of a whole number as the nearest whole number, and refuse
#' a value below the minimum of its setting, also within that tolerance.
#' @param autofit whether the models should be refitted until convergence criteria
#' specified in \code{autofit_control}. Automatic fitting stops once every
#' diagnostic that can be assessed meets its criterion, or at \code{max_time}
#' or \code{max_extend}. Assessability is judged from the draws available at
#' each check. Automatic fitting does not extend a fit for diagnostics that
#' cannot be assessed then (a mixture component or indicator state that no
#' chain has visited, draws that are constant), so a quantity that only more
#' draws would reveal is not waited for; every diagnostic that can be assessed
#' still extends the fit. A fit in which nothing can be assessed stops after
#' its initial sampling (in \code{JAGS_extend()}, after its first extension).
#' When automatic fitting stops with diagnostics that cannot be assessed, a
#' warning of class \code{BayesTools_autofit_not_assessable} (also
#' \code{BayesTools_fit_diagnostic}) names them unless \code{silent = TRUE};
#' it is not stored in the fit's \code{warnings} attribute. Check the returned
#' fit with [JAGS_check_convergence()]. Defaults to \code{FALSE}.
#' @param autofit_control a list of arguments controlling the autofit function.
#' Convergence thresholds and \code{max_time$time} must be finite and non-missing.
#' Set a convergence threshold or \code{max_time} to \code{NULL} to disable that check.
#' Possible options are:
#' \describe{
#'   \item{max_Rhat}{maximum R-hat error for the autofit function.
#'   Defaults to \code{1.05}. R-hat is the larger of the point estimate and
#'   the upper confidence limit of the potential scale reduction factor,
#'   whereas the summary tables show the point estimate (see
#'   [JAGS_check_convergence()]).}
#'   \item{min_ESS}{minimum effective sample size. Defaults to \code{500}.}
#'   \item{max_error}{maximum MCMC error. Defaults to \code{0.01}.}
#'   \item{max_SD_error}{maximum MCMC error as the proportion of standard
#'   deviation of the parameters. Defaults to \code{0.05}.}
#'   \item{max_time}{list with fields \code{time} and \code{unit}, specifying
#'   when the automatic fitting function is stopped. The \code{unit} value
#'   corresponds to the \code{units} argument of \link[base]{difftime}.}
#'   \item{max_extend}{number of times after which the automatic fitting function is stopped.}
#'   \item{sample_extend}{number of samples between each convergence check. Defaults to
#'   \code{1000}. With \code{"auto"}, each extension is sized from the
#'   convergence check that failed, which then assesses every selected
#'   parameter: with \code{n} retained draws per chain and \code{f} the largest
#'   required growth over the parameters (\code{min_ESS / ESS},
#'   \code{(error / max_error)^2}, and \code{(SD_error / max_SD_error)^2} for
#'   the criteria that are set, and at least \code{2} for an R-hat above
#'   \code{max_Rhat}; diagnostics that are not assessable add nothing), the
#'   extension is \code{n * (f - 1) * 1.1} draws per chain rounded up to a
#'   multiple of 100, then at most \code{2 * n} rounded down to a multiple of
#'   100, then at least 1000 (the minimum wins when \code{2 * n} is smaller),
#'   and at most the largest multiple of 100 whose sampling iterations
#'   (draws times \code{thin}) stay within the backend's integer limit.
#'   With \code{max_time}, it is then at most the draws per chain that the
#'   time left allows at the rate observed so far (the time on the
#'   \code{max_time} clock divided by the retained draws per chain run since
#'   that clock started; in \code{JAGS_fit()} the clock starts before the
#'   initial run, so the rate includes its adaptation and burn-in), rounded
#'   down to a multiple of 100; when that is below 100, the fitting stops with
#'   the \code{max_time} warning. In \code{JAGS_extend()}, the first extension
#'   is sized from the check of the supplied fit and, with no rate observed
#'   yet, is not shortened. Without \code{max_time}, each extension of a fit
#'   that cannot converge multiplies the draws per chain by about 2.1 (a
#'   failed R-hat) and up to 3 (large ESS or error deficits), up to
#'   \code{max_extend}. An
#'   extension, of either kind, whose last draw would have an iteration
#'   number beyond \code{.Machine$integer.max}, or whose
#'   \code{(adapt + sample_extend) * thin} adaptation and sampling iterations
#'   (which the backend counts for a sampler it rebuilds for the extension)
#'   would exceed it, is not started: the fitting stops with the last fit and
#'   a warning of its own.}
#'   \item{restarts}{maximum number of fitting attempts when the model fails
#'   to initialize; every failed attempt but the last is retried with new
#'   initial values (\code{restarts = 1} fits once, without a retry). A
#'   failed attempt that is retried is reported as a warning of the fit.
#'   Defaults to \code{10}.}
#'   \item{check_indicators}{whether model indicator variables should be included
#'   in convergence checks, including when \code{monitor} selects a narrower
#'   parameter set. Auxiliary inclusion-probability coordinates remain excluded
#'   unless requested explicitly. Defaults to \code{FALSE}.}
#'   \item{monitor}{optional character vector selecting parameters for
#'   convergence checks. Base names select all indexed elements. Requests are
#'   resolved against the monitored nodes that the summary tables show,
#'   including the derived and auxiliary ones that the default selection
#'   excludes. Base names that are not
#'   monitored are rejected before sampling (error class
#'   \code{BayesTools_parameter_not_found}); an indexed element such as
#'   \code{"mu[2]"} is resolved against the fitted columns after the first
#'   run and fails then when it does not exist. Defaults to \code{NULL}, which
#'   checks the default selection of [JAGS_check_convergence()]: the sampled
#'   parameters of the priors, \code{add_parameters} that depend on a
#'   stochastic node, and the stochastic nodes that formulas monitor (such as
#'   latent random effects and LKJ primitives). Deterministic nodes that
#'   formulas monitor (such as random-effect correlation matrices and their
#'   Cholesky factors) are derived and not checked by default, nor is the
#'   latent slab draw \code{<parameter>_variable} of a spike-and-slab prior
#'   whose gate can be closed and that the model uses only through the gate
#'   (an auxiliary node). With an inclusion fixed at 1 or another use in the
#'   model, the slab draw keeps the role of its slab prior, and a constant
#'   slab is structural; the slab draw of an R-squared budget is private and
#'   cannot be named in \code{monitor}. The node \code{<total>_full} of the
#'   full-model R-squared of an R-squared budget is checked only when
#'   \code{monitor} names it (see [JAGS_check_convergence()]). The role of
#'   every fitted coordinate is stored in the \code{convergence_role} column
#'   of [parameter_coordinates()].}
#'   \item{burnin_max_Rhat}{the threshold of the readiness check between
#'   burn-in and sampling. Defaults to \code{"auto"}, which is
#'   \code{1.7 + 0.9 / chains} (\code{2.15} for two chains, \code{2} for
#'   three, \code{1.925} for four); a number fixes the threshold, an omitted
#'   element takes its default, and \code{NULL} turns the check off. The
#'   check runs, also without \code{autofit}, in the initial fit of
#'   \code{JAGS_fit()} (afresh in each restart attempt; not in
#'   \code{JAGS_extend()} or the automatic extensions after sampling) when
#'   there are at least two chains, the block of the last
#'   \code{min(burnin_extend, burnin)} draws of burn-in, taken every
#'   \code{thin} iterations as in sampling, has at least 100 draws, and JAGS
#'   assigns the model a sampler. The iterations of the block (its draws
#'   times \code{thin}) run with the monitors on; their draws are checked and
#'   then dropped. Each
#'   chain's block is split into halves, and the chains are ready when the
#'   point estimate of the potential scale reduction factor over the
#'   half-chains (\code{coda::gelman.diag()}) is at most \code{burnin_max_Rhat}
#'   for every quantity that the convergence check assesses (the selection of
#'   \code{monitor} and \code{check_indicators}; a requested state of an
#'   indicator, such as \code{"mu_indicator (state 3)"}, that the block does
#'   not visit is not assessable there). A quantity that is constant over the
#'   half-chains, or not finite in each of them, is not assessable; one that
#'   is not finite in some half-chains only fails the check. In a model to
#'   which JAGS assigns no sampler (every node is drawn directly given its
#'   parents, as in a model without data) the chains cannot disagree, and the
#'   whole burn-in runs unmonitored, as with the check off. When the chains are not
#'   ready, a fit with \code{autofit} extends burn-in by blocks of
#'   \code{burnin_extend} draws (\code{burnin_extend * thin} iterations),
#'   each checked alone, until they are
#'   ready, \code{burnin_max_extend} blocks were added, or \code{max_time} is
#'   exceeded (checked before each block); a fit without \code{autofit} keeps
#'   its burn-in. Chains that are still not ready start sampling; a warning
#'   of class \code{BayesTools_burnin_not_converged} (also
#'   \code{BayesTools_fit_diagnostic}) is issued once that initial sampling
#'   of the attempt the fit keeps has finished (a restart attempt that is
#'   discarded warns nothing), before any automatic extension, whatever
#'   \code{silent} is, and kept in the fit's \code{warnings} attribute. When no monitored node lacks
#'   observed descendants, a fit whose chains are ready at once has the same
#'   draws, final states and samplers as with the check off: monitoring changes
#'   no sampler, but JAGS samples a monitored node without observed
#'   descendants (such as a predictive quantity) from the chain's random-number
#'   stream. The check cannot detect chains that are all in the same wrong
#'   state. The automatic value falls with the number of chains: for chains
#'   that agree but are autocorrelated, the statistic has the same typical
#'   value for any number of chains but varies less the more chains are run,
#'   so a threshold that falls with the number of chains keeps false alarms
#'   from becoming more frequent with them and keeps part of the sensitivity
#'   to one deviating chain that a fixed value loses. A slowly mixing fit can
#'   exceed the threshold although its chains agree, because the statistic
#'   grows with the autocorrelation of the block's draws; a larger
#'   \code{thin} then helps when more widely spaced draws are less
#'   correlated, while more burn-in is the remedy for chains that have not
#'   yet reached the same region. With \code{burnin} below 100 the check does
#'   not run, and with \code{burnin} at most \code{burnin_extend} it checks
#'   the whole burn-in.}
#'   \item{burnin_extend}{the number of final burn-in draws, taken every
#'   \code{thin} iterations, that the readiness check assesses, and of each
#'   extension of burn-in (\code{burnin_extend * thin} iterations); at least
#'   \code{100}. Defaults to \code{500}.}
#'   \item{burnin_max_extend}{the largest number of extensions of burn-in, with
#'   \code{autofit} only. Defaults to \code{10}. An extension after which the
#'   last retained draw would have an iteration number beyond
#'   \code{.Machine$integer.max} is not run; the warning then names that
#'   limit.}
#' }
#' @param parallel whether to distribute chains over PSOCK worker processes.
#' Defaults to \code{FALSE}, which runs all chains in the calling process.
#' Each sampling process uses one JAGS thread.
#' @param cores maximum number of workers when \code{parallel = TRUE},
#' defaults to \code{chains}.
#' @param silent whether the function should proceed silently, defaults to \code{TRUE}
#' @param seed seed for random number generation by \code{JAGS_fit()}: an
#'   integer between \code{-.Machine$integer.max} and \code{.Machine$integer.max}.
#'   Draws are reproducible for the same \code{seed}, \code{chains}, and R
#'   random-number generator settings (\code{RNGkind()}), and, with
#'   \code{parallel = TRUE}, the same \code{cores} and backend versions. Initial values are
#'   drawn from the priors after \code{set.seed(seed)}, and each chain's JAGS
#'   random-number seed is drawn from the same seed with
#'   \code{sample.int(.Machine$integer.max, chains)} (see
#'   \code{\link{JAGS_get_inits}}). A chain's JAGS seed therefore does not
#'   depend on the number of chains, but the JAGS generator does: with more
#'   than four chains it changes from \code{"base::Super-Duper"} to
#'   \code{"lecuyer::RngStream"}, so the draws of a chain differ between fits
#'   with up to four and with more chains. The chains of adjacent seeds (e.g.,
#'   \code{seed} and \code{seed + 1}) do not share random-number streams.
#'   Automatic restarts after a failed initialization (see \code{restarts} in
#'   \code{autofit_control}) draw their seeds from a separate stream of the
#'   same seed (the first L'Ecuyer-CMRG substream), so the i-th restart does
#'   not repeat the fit with \code{seed + i}. A seeded fit restores the
#'   caller's random-number state (\code{.Random.seed} and \code{RNGkind()})
#'   when it returns. With \code{seed = NULL}, the initial values are drawn
#'   from one seed taken from the caller's random-number stream (see
#'   \code{\link{JAGS_get_inits}}), which the fit then continues to use.
#' @param worker_output optional file path for parallel worker stdout and stderr.
#'   The parent directory must exist. Workers append to the same file, so messages
#'   can interleave. \code{NULL} retains the backend default of discarding worker
#'   output. This setting is call-specific and is not retained with the fit;
#'   supply it again to \code{JAGS_extend()} when needed. Connection failures stop
#'   automatic fitting retries and preserve the original backend error.
#' @param sampler_gates whether the branch parameters of a publication-bias
#'   mixture prior (a [prior_mixture()] of [prior_none()], [prior_PET()],
#'   [prior_PEESE()], [prior_weightfunction()], [prior_phacking()], and
#'   [prior_bias()] branches) are declared to the gated sampler of the
#'   BayesTools JAGS module: while its branch is not selected, a parameter is
#'   drawn directly from its prior instead of by slice sampling. A branch whose
#'   nodes the model uses outside the mixture composition (in
#'   \code{model_syntax}, another prior, or a formula) is not gated. Defaults to
#'   \code{FALSE}.
#' @param sampler_blocks optional list of character vectors of names of the
#'   combined prior list (\code{prior_list} and the formula priors). The scalar
#'   parameters of the priors of one vector are updated jointly by the factor
#'   slice sampler of the BayesTools JAGS module, which slice-samples along the
#'   principal directions of their posterior covariance learned during
#'   adaptation. A block may contain simple continuous scalar priors, treatment
#'   and independent factor priors, a single weight function, PET and PEESE
#'   priors, direct random-effect SDs and scalar correlations with simple
#'   continuous scalar priors, and the allocation SD and Dirichlet allocation
#'   weights of a random-effect variance allocation; a prior may be in one block
#'   only. A
#'   block that expands to fewer than two parameters is not declared and is
#'   recorded as declined. \code{sampler_blocks} may also be a function of one
#'   argument, the combined prior list (formula priors under their final names
#'   and with their attributes), called once by \code{JAGS_fit()}, that returns
#'   \code{NULL} or such a list. Defaults to \code{NULL}.
#'   Neither \code{sampler_gates} nor \code{sampler_blocks} changes the model or
#'   its posterior distribution, only the draws. Invalid declarations stop with
#'   an error of class \code{BayesTools_sampler_declaration_error}. The
#'   declarations are stored in \code{attr(fit, "sampler_declarations")}, which
#'   \code{JAGS_extend()} keeps: a list of the data frames \code{gates},
#'   \code{blocks} and \code{declined} (one row per declined gate branch or
#'   block, with its \code{kind}, \code{prior}, \code{branch} or \code{block},
#'   \code{nodes} and \code{reason}).
#'   For successful fits with gate declarations, \code{gate_claims} records the
#'   sampler assignment for each gate when the reported JAGS node can be matched.
#'   A gate whose assignment status or sampler differs across workers has
#'   status \code{"mixed"}.
#'   A density that cannot be calculated (NaN)
#'   at a point the factor slice sampler evaluates stops the fit with a JAGS
#'   error, as with the stock samplers.
#' @param sampler_joint optional package callback accepting `prior_list`,
#'   `formula_design` and `data`. It receives the combined bound prior list,
#'   the finalized formula designs and the combined model and formula data,
#'   once before compilation. Return `NULL` to decline, or a list with a
#'   nonempty `markers` list and optional `data` list of named finite numeric
#'   constants that are referenced by the markers. Each marker specifies a fresh
#'   `name`, an ordered `arguments` list and one of `tag` or `distribution`.
#'   Each argument contains one or more node references
#'   (bare names or positive integer subscripts or ranges) or finite numeric
#'   literals. Multiple entries in one argument are combined with `c()`.
#'   References can come from the existing model and data or the callback's
#'   numeric constants. Marker names are reserved to the declarations.
#'   A `tag` is a registered deterministic JAGS function with a name prefixed
#'   with `<lowercased-module>_` for a provider listed in `jags_modules`. It must
#'   return a fixed finite value for admissible arguments. Use a dedicated
#'   function without aliases. The model must reserve that function for tags
#'   to prevent JAGS from reusing a scientific node. The tag creates an
#'   unmonitored terminal node with no observed likelihood contribution.
#'   The BayesTools finite readout functions are reserved for `sampler_probabilities`.
#'   A `distribution` must be a normalized point mass at zero for every
#'   admissible parent value. Its marker is observed at zero.
#'   Use a distribution name prefixed with
#'   `d<lowercased-module>_` for a provider listed in `jags_modules`, or use
#'   the BayesTools block marker `dbt_block`. Declare BayesTools blocks through
#'   one of `sampler_joint` or `sampler_blocks`. Use `sampler_gates` for model-verified
#'   gates, which take precedence over `dbt_block` when both mark a node.
#'   Supply package and module requirements through `required_packages`
#'   and `jags_modules`. The
#'   validated declaration is stored in the `joint` entry of
#'   `attr(fit, "sampler_declarations")`. Extensions reuse the compiled model
#'   text and data.
#' @param sampler_probabilities optional character vector of sampled finite
#'   indicator node names or scalar indexed references in the compiled model.
#'   `fit$sampler_probabilities` gives one entry per requested indicator.
#'   The recorder can replace an active JAGS 5 `base::Finite` update for a
#'   full-rank scalar `dbern` or `dcat` with fixed integer support starting at
#'   0 or 1, respectively. It preserves competing sampler assignments. Its
#'   entry is an `mcmc.list` with one row per retained draw in the same chain
#'   and iteration order as the model draws. The columns `p[k]` and
#'   `log_p[k]` are conditional probabilities and log probabilities at the
#'   indicator update in that iteration for support label `k`. The columns
#'   `selected` and `lower` give the sampled label and the lowest support
#'   label. Compiled aliases of one node return the same trace. An entry is
#'   `NULL` when no recorder was assigned to that node. A probability trace
#'   requires the same availability and support labels
#'   on every worker.
#'   Extensions append the corresponding rows. By default no probabilities
#'   are recorded. An incomplete or incompatible recording raises a
#'   `BayesTools_sampler_probabilities_error` backend condition.
#' @param sampler_nested_weights logical. Share physical weight coordinates for eligible
#'   nested cumulative one-sided weights in a publication-bias mixture.
#'   The scientific priors and public weights are preserved. Unsupported pairs
#'   and mixtures whose private weight nodes are explicitly used or monitored
#'   keep their ordinary parameterization. The `nested_weights` entry in
#'   `attr(fit, "sampler_declarations")` records the two branch indices when
#'   sharing was used or the reason it was declined. Defaults to `FALSE`.
#' @param sampler_policy the sampler policy of the fit: \code{NULL} (the
#'   default), \code{"default"}, or \code{"jags"}; any other value stops with
#'   an error of class \code{BayesTools_sampler_policy_error} (also
#'   \code{BayesTools_sampler_declaration_error}). With \code{NULL} the fit is
#'   the fit without a policy. \code{"default"} applies the current rule set of
#'   BayesTools, which chooses samplers and sampled parameterizations from the
#'   prior types and the model structure. A rule fills only what the caller
#'   left undeclared: an explicit \code{random_block(parameterization = )}, an
#'   explicit top-level \code{prior_random(parameterization = )},
#'   \code{sampler_blocks}, \code{sampler_gates} and \code{sampler_joint} take
#'   precedence. The rule set of \code{"default"} may gain rules between
#'   versions of BayesTools, so a seeded fit under it is reproducible within a
#'   version; a fit records what applied. In this version the rule set has
#'   one rule: a [prior_R2()] budget under \code{gate_action = "remove"} with
#'   at least two units whose model can lack some of its terms (inclusion
#'   gates, a spike-and-slab total, or terms the formula lacks) gets a
#'   sampler that redraws the part of the budget held by closed and absent
#'   terms, which the likelihood does not see. The posterior is the same, and
#'   the full-model R-squared \code{<name>{full}} mixes faster.
#'   \code{attr(fit, "sampler_declarations")$r2_orbit} records each such
#'   budget, whether the sampler took it (\code{"owned"}) or not
#'   (\code{"declined"}, with the \code{reason}), and the sampler's counters. Other fits
#'   under \code{"default"} equal the fit without a policy except for its
#'   record. \code{"jags"} is the way back to the stock samplers
#'   of JAGS: no sampler of the BayesTools JAGS module and no policy
#'   parameterization. The \code{sampler_gates}, \code{sampler_blocks},
#'   \code{sampler_joint}, \code{sampler_probabilities} and
#'   \code{sampler_nested_weights} are checked for type and syntax and then
#'   set aside: they are not used, so their references to model nodes are not
#'   checked and their functions are not called. Those that were set are
#'   named in the record, without a warning. A model syntax that uses the
#'   sampler marker distributions of the module (\code{dbt_gate},
#'   \code{dbt_block}, \code{dbt_r2_orbit}) or calls its sampler tag functions
#'   (\code{bt_finite_tag}, \code{bt_finite_witness_tag}) is refused with a
#'   \code{BayesTools_sampler_policy_error}; its other distributions stay
#'   available. Parameterizations declared in
#'   [prior_random()] and [random_block()] are part of the model and stay. A
#'   fit under a policy stores its record in
#'   \code{attr(fit, "sampler_policy")}: a list of the \code{name} of the
#'   policy, the \code{rules} that applied, the \code{choices} the rules made
#'   (a data frame with one row per choice, with its \code{rule}, the formula
#'   \code{parameter}, the \code{target} block or parameter, the chosen
#'   \code{value}, the value it \code{replaced}, and the \code{reason}; no rows
#'   when no rule made a choice; a budget that the R-squared rule applied to
#'   has the \code{rule} \code{"r2_orbit"}, the formula that owns it as
#'   \code{parameter} (\code{NA} for a budget bound outside the fit's
#'   formulas), its prior name as \code{target}, the
#'   \code{value} \code{"orbit"} and nothing \code{replaced}) and the sampler
#'   arguments that \code{"jags"} \code{ignored}. Nothing that extends or rebuilds a fit applies a rule:
#'   \code{JAGS_extend()} keeps the record with the compiled model, and the
#'   formula rebuilds of [JAGS_bridgesampling()] and [JAGS_formula_draws()]
#'   read the parameterizations from the fitted formula designs (see
#'   \code{parameterization} in [prior_random()]). A record that is malformed
#'   or does not match the fitted designs stops \code{JAGS_extend()} and the
#'   formula rebuild of [JAGS_bridgesampling()] with an error of class
#'   \code{BayesTools_refit_required}.
#' @param add_parameters vector of additional parameter names that should be
#' monitored but were not specified in the \code{prior_list}. Automatic fitting
#' checks their convergence like that of the other parameters. Fully observed
#' data and a node that the model syntax defines deterministically (\code{<-} or
#' \code{=}) from data and constants only are structural constants and do not
#' block convergence. A
#' node that is stochastic (\code{~}) or depends on a stochastic node is
#' checked, and its constant draws are not assessable (see
#' \code{allow_not_assessable} in [JAGS_check_convergence()]). A name that repeats a parameter
#' of \code{prior_list} is refused. A parameter that a formula needs monitored,
#' such as the scalar SD source of a random-effect block
#' (\code{random_sd_source("tau")}), is added automatically and, when
#' \code{prior_list} already holds its prior, is monitored through that prior.
#' @param required_packages character vector specifying list of packages containing
#' JAGS models required for sampling (in case that the function is run in parallel or in
#' detached R session). Defaults to \code{NULL}. Parallel workers must load
#' the same versions and native library builds as the parent session. When
#' developing packages with \code{load_all()}, install matching builds into
#' a library and set \code{R_LIBS_USER} before starting R and its workers.
#' @param jags_modules character vector specifying JAGS modules required by the
#' generated model syntax. Defaults to \code{NULL}.
#' @param runtime_setup optional function accepting one \code{context} list. After
#' required packages and JAGS modules load, it is called with \code{phase = "start"}
#' in the calling process, then each parallel worker. The context contains
#' \code{role} (\code{"local"}, \code{"coordinator"}, or \code{"worker"}),
#' \code{chains} (total chains), \code{processes} (sampling processes),
#' \code{process_id} (one-based worker index, or zero for the coordinator),
#' \code{process_chains} (chains assigned to this process; zero for the
#' coordinator), and \code{parallel}. Chains are divided round-robin among at
#' most \code{min(cores, chains)} workers. On exit, including fitting failures,
#' workers are stopped before the calling process receives \code{phase = "finish"}
#' with its original topology context. Worker processes do not receive a finish
#' callback. If stopping workers fails, a warning is issued and the finish
#' callback is not run; cleanup still attempts every remaining worker and
#' closes failed connections. This permits releasing coordinator resources before
#' parallel work and restoring them afterward. Return values are ignored. The callback must be
#' idempotent, must not change random-number generator state, and should capture
#' only small immutable settings. Packages it uses must be included in
#' \code{required_packages}. The callback is stored with the fit;
#' \code{JAGS_extend()} reuses it with the current chain and worker topology.
#' Supplying \code{NULL} explicitly disables replay.
#' @param runtime_cache optional function accepting \code{context} and
#' \code{state = NULL} for optional computational caches. It must not change
#' inference targets or random-number state and must capture only small settings.
#' After runtime setup, a fit or extension calls it with \code{context$phase = "restore"}
#' and a list of prior process shards assigned to this process (empty for new
#' fits or workers without an assigned shard). Each prior shard
#' is sent to at most one current process, in round-robin order; shards are not
#' duplicated when worker count increases. Before workers stop, a completed fit
#' calls it with \code{context$phase = "capture"} and \code{state = NULL}.
#' Capture returns one serializable shard, or \code{NULL} to retain no state.
#' The fitted object's \code{runtime_state} attribute stores process shards
#' separately from its small \code{runtime_cache} callback. Backend extension
#' calls receive neither attribute. \code{JAGS_extend()} restores old state
#' independently of whether its callback elects to capture fresh state.
#' Callback warnings and errors are reported without discarding valid draws;
#' a failed capture callback leaves a \code{NULL} shard for its process. If a
#' worker connection fails during capture, no shard is retained from any
#' process for that fit. Capture warnings, including such failures, are also
#' recorded in the fit's \code{warnings} attribute. Error and interrupt cleanup does
#' not attempt capture; ordinary runtime cleanup still runs. Retained R snapshots,
#' serialization buffers, and the caller's old fitted object consume memory in
#' addition to active cache storage. Callback packages must be listed in
#' \code{required_packages}. Passing \code{NULL} disables capture and restore.
#' @param runtime_report optional function accepting one \code{context} list,
#' as for \code{runtime_setup} but with \code{context$phase = "report"}, that
#' reads small values of a process, such as sampler counters. It is called in
#' every process that ran chains (the calling process of a serial fit, each
#' worker of a parallel fit) after every backend run: the initial run, each
#' restart attempt, each automatic extension, and each extension of
#' \code{JAGS_extend()}. JASP sampling batches share one report for the initial run.
#' An error in a JASP progress callback propagates to the caller. If warmup
#' has completed, the reporting callback runs before the error propagates.
#' The callback must not change
#' inference targets or random-number state, must capture only small settings,
#' and returns \code{NULL} or a small serializable value. The values of runs
#' that do not give the returned fit (failed attempts and failed extensions)
#' are dropped; the callback is still called after them, so that
#' read-and-clear state starts the next run clean, but not after a worker
#' connection failure. The \code{runtime_report_values} attribute of a fit is
#' the list of the kept runs of the call, in order, each a list with one
#' element per process (\code{NULL} elements kept in place); it is \code{NULL}
#' when no process reported a value, and a fit that failed has none. Callback
#' warnings and errors are signalled with the process they came from and
#' recorded in the fit's \code{warnings} attribute when the run is kept. A
#' callback error leaves \code{NULL} for its process; after a warning, the
#' value is kept. A failed transport of the report leaves \code{NULL} for every
#' process, with one warning. The callback is stored as the
#' \code{runtime_report} attribute; \code{JAGS_extend()} reuses it and reports
#' only its own runs (the values of the extended fit are not carried over).
#' Callback packages must be listed in \code{required_packages}. Passing
#' \code{NULL} disables the report.
#' @param fit a 'BayesTools_fit' object (created by \code{JAGS_fit()} function) to be
#' extended. A derived-draw view signals
#' \code{BayesTools_draws_view_sampling_unavailable}, also
#' \code{BayesTools_sampling_unavailable} and
#' \code{BayesTools_draws_view_unavailable}, before runtime arguments are forced;
#' extend its \code{original_fit} and regenerate it with [JAGS_with_draws()].
#' Fits created by BayesTools 0.4.0 or earlier (runjags fits) and fits
#' without the parameter map and fit contract of this version of BayesTools
#' must be refitted: they stop with an error of class
#' \code{BayesTools_refit_required} (see [JAGS_validate_fit_contract()]).
#' Fitting and extending stop with an error of class
#' \code{BayesTools_numeric_locale} in a session whose numeric locale does not
#' use a point as the decimal mark (R's default is the \code{"C"} locale):
#' JAGS would read the numeric constants of the model only up to the decimal
#' point. The names of the internal nodes that the fit generates (the
#' random-effect, allocation, and R-squared budget nodes and the data of a
#' formula, and the auxiliary nodes of a prior such as \code{<name>_indicator}
#' or \code{prior_par_z_<name>}) are reserved: a \code{prior_list} or
#' \code{data} entry, or a node that \code{model_syntax} defines, of such a
#' name, with any index and in any statement, stops before JAGS is called with
#' an error of class \code{BayesTools_generated_node_name} (parent class
#' \code{BayesTools_node_name_clash}) whose fields \code{name}, \code{source},
#' and \code{owner} name it and what generates it; a \code{data} entry
#' identical to the data that a formula generates under that name is the same
#' data, except for the constants of a diluted R-squared budget (such as
#' \code{mu_R2_gate_slab2}), whose name a \code{data} entry may not take even
#' when identical and \code{model_syntax} may not even read. A
#' \code{prior_list} entry named exactly like a formula parameter
#' whose prior defines a node of that name stops with the same class. Other
#' definitions, also of a formula parameter or its coefficients, are left to
#' JAGS. The errors of the checks of formula coefficient,
#' R-squared, and sampler marker names that catch such a name first have this
#' class too.
#' @param ... additional hidden arguments
#'
#' @details Each chain starts from initial values drawn from the priors (see
#' [JAGS_get_inits()]). A continuous prior initialized as one scalar node, such
#' as a continuous formula coefficient or the SD of a random-effect block, can
#' declare the region of its initial values with
#' \code{attr(prior, "init_range") <- c(lower, upper)}: each chain then starts
#' at a draw from the prior restricted to the range (to the resolution of its
#' quantile function, so that chains can share a start in a very narrow
#' range), or at the value of equal bounds, and the model and its posterior
#' are unchanged. The quantiles of the range are checked before drawing; this
#' covers the bulk of the range, and a start drawn in its extreme tails that is
#' not a usable value of the prior is refused when it is drawn, which another
#' seed or a narrower range avoids. On a factor prior, the range applies to
#' every coordinate of the term's node (see [JAGS_get_inits()]), so that, for
#' example, the starts of the coefficients of a factor in a logistic model
#' can be kept away from saturated probabilities.
#' Restarts after a failed initialization draw from the same ranges, and
#' \code{JAGS_extend()} continues from the stored states.
#' In a mixed model, the intercept, the coefficients (also of factor terms,
#' and a continuous coefficient with a fixed-scale ridge or lasso prior) and
#' the random-effect SDs can declare where they start, and an R-squared budget
#' the start of its total R-squared, on the Beta \code{total} of
#' [prior_R2()]. The other priors that a budget owns, ordered priors and the
#' other regularized priors cannot, and refuse the attribute.
#'
#' @examples \dontrun{
#' # simulate data
#' set.seed(1)
#' data <- list(
#'   x = rnorm(10),
#'   N = 10
#' )
#' data$x
#'
#' # define priors
#' priors_list <- list(mu = prior("normal", list(0, 1)))
#' # start every chain with 'mu' between -1 and 1 (the prior is unchanged)
#' attr(priors_list$mu, "init_range") <- c(-1, 1)
#'
#' # define likelihood for the data
#' model_syntax <-
#'   "model{
#'     for(i in 1:N){
#'       x[i] ~ dnorm(mu, 1)
#'     }
#'   }"
#'
#' # fit the models
#' fit <- JAGS_fit(model_syntax, data, priors_list)
#' }
#'
#' @return A successful fit is a \code{BayesTools_fit}. It contains the sampled
#' chains, model and data used for compilation, monitored nodes, and final
#' per-chain parameter and RNG states. Extract the chains with
#' \code{coda::as.mcmc.list(fit)}. The sampler table \code{fit$samplers} is from
#' the most recent successful backend run. For parallel fits it is the first
#' worker's table. If worker assignments differ, \code{fit$samplers_by_worker}
#' gives each worker's \code{chains} and \code{samplers}.
#'
#' A fit that cannot be compiled, initialized or sampled is returned, not
#' raised, as the error condition of its last attempt with the additional
#' first class \code{BayesTools_fit_error}; it still inherits \code{"error"}
#' and its original classes, so that
#' \code{if(inherits(fit, "BayesTools_fit_error")) stop(fit)} raises it. Its
#' fields are \code{phase}, \code{jags_message} (the original message,
#' verbatim) and \code{attempts} (the fitting attempts made: at most
#' \code{restarts} of \code{autofit_control}, fewer when a failure stops the
#' restarts, and \code{0} when the data block of the model could not be run
#' before the first attempt). \code{phase} is \code{"compile"} when JAGS could
#' not parse or compile the model with its data (or run its data block),
#' before any initial value was read; \code{"initialize"} when it could not
#' set the initial values of a chain or initialize the model from them, such
#' as \code{"Node inconsistent with parents"} for a starting value at which an
#' observation is impossible, or another failure of JAGS's initialization of
#' the model; \code{"sample"} when JAGS failed in adaptation, burn-in or
#' sampling; and \code{NA} for a failure outside these steps, such as a lost
#' connection to the parallel workers or a failed check of the draws JAGS
#' returned. Its message (\code{conditionMessage()}) is the
#' original message, followed for an initialization failure by one sentence
#' with the remedies: declare where the chains start with
#' \code{attr(prior, "init_range")}, raise \code{restarts}, or use priors that
#' keep the starting values in the range where the likelihood can be
#' evaluated. When the node JAGS names is the SD, the precision computed
#' from it, or the group effects of a random-effect block that the fit
#' mean-centers, one more sentence says that the SDs of that block were zero,
#' too close to zero or not finite at the start and how to avoid it (see
#' [prior_random()]), and the field
#' \code{block} names the block.
#'
#' \code{JAGS_extend()} rebuilds the sampler from the stored states, adapts
#' it for \code{adapt * thin} iterations when needed, then appends draws
#' without further burn-in. A saved and reloaded fit extends from the same state.
#' Its extensions continue, as automatic fitting in \code{JAGS_fit()}, until
#' every diagnostic that can be assessed meets the criteria of
#' \code{autofit_control} after an extension, or until \code{max_time} or
#' \code{max_extend} stops them. Within one call, automatic extensions
#' continue the serial sampler. JASP fits
#' also keep parallel worker samplers through progress updates and automatic
#' extensions. Other parallel fits rebuild at each extension. The returned fit stores
#' ordinary R data and can be serialized with \code{saveRDS()}.
#'
#' The \code{adaptation} attribute of a fit records the adaptation settings
#' in draws at the fit's thinning (the backend adapts for \code{adapt * thin}
#' iterations where a sampler adapts): \code{initial}, the \code{adapt} of
#' \code{JAGS_fit()}, and \code{extensions}, a data frame with one row
#' per backend extension (automatic extensions of \code{JAGS_fit()} and the
#' extensions of \code{JAGS_extend()}) giving the \code{adapt} passed to the
#' backend and whether the backend \code{rebuilt} the sampler, the only case in
#' which it adapts. Warnings of the backend that adaptation was incomplete
#' (class \code{BayesTools_adaptation_incomplete}, also
#' \code{BayesTools_fit_diagnostic}) are issued and also kept in the fit's
#' \code{warnings} attribute.
#'
#' The \code{burnin_check} attribute of a fit records the readiness check
#' between burn-in and sampling (see \code{burnin_max_Rhat} in
#' \code{autofit_control}); it is \code{NULL} when the check did not run. It
#' runs in the initial fit of \code{JAGS_fit()} only, afresh in each restart
#' attempt, and not in \code{JAGS_extend()}, the automatic extensions after
#' sampling, or a model without samplers. The record holds
#' \code{burnin_max_Rhat} (the threshold used, a number also when it was
#' \code{"auto"}), \code{block} (the draws of the checked end of the
#' requested burn-in), \code{burnin_extend}, \code{thin} (the thinning of the
#' checked draws), \code{blocks} (one row per checked block, with its
#' \code{draws} and its largest value \code{Rhat} and \code{parameter}),
#' \code{extension} (the draws added to burn-in),
#' \code{status} (\code{"ready"}, \code{"not_ready"}, or
#' \code{"not_assessable"} when no quantity could be assessed, which makes no
#' claim of readiness and extends nothing), \code{stop_reason}
#' (\code{"ready"}, \code{"max_extend"}, \code{"max_time"},
#' \code{"iteration_limit"}, \code{"no_autofit"}, or \code{"not_assessable"}),
#' and \code{failing} (the
#' quantities of the last block above the threshold, with their values). Its
#' counts are draws at the fit's thinning, as are \code{fit$sample} and
#' \code{fit$burnin}, the burn-in that was run; each draw stands for
#' \code{thin} iterations, which the iteration numbers of the draws and of
#' \code{sampler_probabilities} count.
#'
#' @seealso [JAGS_check_convergence()]
#'
#' @export JAGS_fit
#' @export JAGS_extend
#' @name JAGS_fit
NULL

# The adaptation record of a fit: the initial setting and, per backend
# extension, the requested adaptation length and whether it rebuilt the sampler.
.bt_adaptation_record <- function(initial){

  list(
    initial    = as.integer(initial),
    extensions = data.frame(adapt = integer(), rebuilt = logical())
  )
}

.bt_adaptation_add_extension <- function(record, adapt, rebuilt){

  record$extensions <- rbind(
    record$extensions,
    data.frame(adapt = as.integer(adapt), rebuilt = rebuilt)
  )
  record
}

# The adaptation policy belongs to the stored fit.
.bt_fit_adaptation_record <- function(fit){

  record <- attr(fit, "adaptation", exact = TRUE)
  valid <- is.list(record) && identical(names(record), c("initial", "extensions")) &&
    is.integer(record$initial) && length(record$initial) == 1L &&
    !is.na(record$initial) && record$initial >= 0L &&
    is.data.frame(record$extensions) &&
    identical(names(record$extensions), c("adapt", "rebuilt"))
  if(!valid){
    .bt_stop_refit_required(
      "The fitted object's adaptation record is malformed. Refit the model with this version of BayesTools."
    )
  }
  record
}

# Record warnings issued by the sampling process alongside the draws.
.bt_collect_adaptation_warnings <- function(expr){

  messages <- character()
  value <- withCallingHandlers(expr, warning = function(condition){
    if(inherits(condition, "BayesTools_adaptation_incomplete")){
      messages <<- c(messages, conditionMessage(condition))
    }
  })
  list(value = value, warnings = messages)
}

# Whether an extension of 'sample' draws per chain keeps its iterations within
# the integer range. A sampler rebuilt for the extension adapts for
# 'adapt * thin' iterations and then samples 'sample * thin', which rjags
# counts as an integer (it numbers the first draw 'adapt * thin + thin' in
# integer arithmetic); and the public iteration number of the fit's last draw
# (the chains' coda timing, used by the draw geometry) moves 'sample * thin'
# further. 'adapt' and 'sample' count draws at the fit's thinning. An
# extension that would leave the range is not started. An object without
# 'thin' cannot be run and is left to the backend; chains without timing
# have no public iteration numbers to keep in range.
.bt_extension_fits_iterations <- function(fit, sample, adapt){

  thin <- fit[["thin"]]
  if(length(thin) == 1L && (as.double(adapt) + sample) * thin > .Machine$integer.max){
    return(FALSE)
  }
  timing <- lapply(fit[["mcmc"]], attr, which = "mcpar", exact = TRUE)
  if(length(timing) == 0L || any(lengths(timing) != 3L)){
    return(TRUE)
  }
  last <- max(vapply(timing, function(mcpar) as.double(mcpar[[2L]]), numeric(1)))
  last + as.double(sample) * timing[[1L]][[3L]] <= .Machine$integer.max
}

# The warning of automatic fitting stopped by the integer range of the
# iteration numbers.
.bt_iteration_limit_message <- function(sample){

  paste0("The automatic model fitting was terminated due to the iteration limit: an extension of ",
    format(sample, scientific = FALSE), " draws per chain would number the draws beyond the largest iteration number (",
    .Machine$integer.max, "). Use a smaller 'adapt', 'burnin', or 'sample' times 'thin' ",
    "to leave room for extensions.")
}

# A JASP fit keeps its compiled samplers in its private workers through autofit.
.bt_run_extension <- function(fit, sample, adapt, cl, silent){

  rebuilt <- if(is.null(cl)) is.null(fit[["live_model"]]) else !isTRUE(fit[["live_model"]])
  run <- .bt_collect_adaptation_warnings(.JAGS_run_backend(
    .bt_rjags_extend,
    list(fit = fit, sample = sample, adapt = as.integer(adapt), cl = cl, silent = silent)
  ))
  list(
    extension = run$value,
    rebuilt   = rebuilt,
    warnings  = run$warnings
  )
}

# The runtime report after one backend run ('result': the run's fit or error).
# The callback runs after every attempt, so that a consumer with read-and-clear
# state starts the next attempt clean, but not when the workers are gone; the
# values and warnings of a run are retained only when the run succeeded.
.bt_runtime_report_after_run <- function(reports, runtime_report, result,
                                         chains, cl = NULL){

  if(is.null(runtime_report) ||
     inherits(result, "BayesTools_JAGS_worker_connection_error")){
    return(reports)
  }
  report <- .JAGS_capture_runtime_report(runtime_report, chains, cl)
  if(inherits(result, "error")){
    return(reports)
  }
  list(
    runs     = c(reports$runs, list(report$values)),
    warnings = c(reports$warnings, report$warnings)
  )
}

# The error JAGS_fit() returns for a fit that could not be compiled,
# initialized or sampled: the condition of the last attempt with the class
# 'BayesTools_fit_error' first and the fields 'phase' (recorded by the fitting
# step that failed, .bt_fit_phase(); NA outside these steps), 'jags_message'
# (the original message) and 'attempts'. The message of an initialization
# failure adds the remedies after the original message; it names
# 'autofit_control$restarts' only when the call retries ('restarts', FALSE on
# the JASP path, which runs one attempt). When the failing node is the SD,
# precision or group effects of a block that the fitted formula designs
# 'formula_design' (by parameter) record as mean-centered
# (.bt_mean_centered_start_block()), a last sentence names the block, which
# is also the field 'block'.
.bt_fit_error <- function(condition, attempts, restarts = TRUE, formula_design = NULL){

  phase <- condition[["bt_fit_phase"]]
  if(is.null(phase)){
    phase <- NA_character_
  }
  jags_message <- conditionMessage(condition)
  condition[["bt_fit_phase"]] <- NULL
  if(identical(phase, "initialize")){
    block <- .bt_mean_centered_start_block(jags_message, formula_design)
    condition$message <- paste0(
      jags_message, if(!grepl("\n$", jags_message)) "\n",
      "The initial values drawn in ", attempts, if(attempts == 1L) " attempt" else " attempts",
      " could not start the model: declare where the chains start with ",
      "'attr(prior, \"init_range\")', ", if(restarts) "raise 'autofit_control$restarts', ",
      "or use priors that keep the starting values in the range where the likelihood can be evaluated.",
      if(!is.null(block)) paste0(
        " The SDs of the mean-centered random-effect block '", block, "' were zero, too close to ",
        "zero or not finite at the start; set 'parameterization' to 'noncentered' for this block (random_block()), ",
        "or use an SD prior and multiplier that stay away from zero.")
    )
    condition$block <- block
  }
  condition$phase        <- phase
  condition$jags_message <- jags_message
  condition$attempts     <- as.integer(attempts)
  class(condition) <- unique(c("BayesTools_fit_error", class(condition)))
  condition
}

.bt_runtime_reports_empty <- function(){

  list(runs = list(), warnings = character())
}

.bt_append_fit_warnings <- function(fit, messages){

  if(length(messages) == 0L){
    return(fit)
  }
  attr(fit, "warnings") <- unique(c(
    attr(fit, "warnings", exact = TRUE),
    messages
  ))
  fit
}

#' @rdname JAGS_fit
JAGS_fit <- function(model_syntax, data = NULL, prior_list = NULL, formula_list = NULL, formula_data_list = NULL, formula_prior_list = NULL, formula_scale_list = NULL,
                     chains = 4, adapt = 500, burnin = 1000, sample = 4000, thin = 1,
                     autofit = FALSE, autofit_control = list(max_Rhat = 1.05, min_ESS = 500, max_error = 0.01, max_SD_error = 0.05, max_time = list(time = 60, unit = "mins"), sample_extend = 1000, restarts = 10, max_extend = 10, check_indicators = FALSE, monitor = NULL, burnin_max_Rhat = "auto", burnin_extend = 500, burnin_max_extend = 10),
                     parallel = FALSE, cores = chains, silent = TRUE, seed = NULL,
                     add_parameters = NULL, required_packages = NULL,
                     formula_random_prior_list = NULL, formula_random_effects_compile_list = NULL,
                     jags_modules = NULL, runtime_setup = NULL, runtime_cache = NULL, worker_output = NULL,
                     sampler_gates = FALSE, sampler_blocks = NULL, runtime_report = NULL,
                     sampler_joint = NULL, sampler_probabilities = NULL, sampler_nested_weights = FALSE,
                     sampler_policy = NULL, ...){

  .bt_check_numeric_locale()
  # A seeded fit leaves the caller's random-number state as it found it.
  if(!is.null(seed)){
    rng_state <- .bt_rng_state()
    on.exit(.bt_rng_restore(rng_state), add = TRUE)
  }
  dots <- list(...)
  worker_output <- .JAGS_validate_worker_output(worker_output)

  ### check input
  model_syntax <- .check_JAGS_syntax(model_syntax)
  JAGS_check_and_list_fit_settings(chains, adapt, burnin, sample, thin, autofit, parallel, cores, silent, seed)
  # The validator accepts counts within a tolerance of a whole number, which
  # rjags would truncate (a 'thin' of 2 - 1e-9 thins by 1): run the whole
  # numbers it accepted. 'adapt', 'burnin' and 'sample' count draws at the
  # fit's thinning; the backend runs each times 'thin' iterations.
  chains <- .JAGS_whole_count(chains)
  cores  <- .JAGS_whole_count(cores)
  adapt  <- .JAGS_whole_count(adapt)
  burnin <- .JAGS_whole_count(burnin)
  sample <- .JAGS_whole_count(sample)
  thin   <- .JAGS_whole_count(thin)
  # only automatic fitting extends the fit by 'sample_extend'
  autofit_control <- JAGS_check_and_list_autofit_settings(autofit_control, skip_sample_extend = !autofit)
  # The readiness check between burn-in and sampling looks at a block of the
  # last 'burnin_extend' draws of burn-in (all of burn-in when shorter), if
  # they are at least 100 and there are at least two chains.
  burnin_settings <- .bt_burnin_check_settings(autofit_control)
  burnin_max_Rhat <- .bt_burnin_threshold(burnin_settings[["burnin_max_Rhat"]], chains)
  readiness_block <- min(burnin_settings[["burnin_extend"]], burnin)
  check_readiness <- !is.null(burnin_max_Rhat) && chains >= 2 && readiness_block >= 100
  check_char(add_parameters, "add_parameters", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  check_char(required_packages, "required_packages", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  check_char(jags_modules, "jags_modules", check_length = 0, allow_NULL = TRUE, allow_NA = FALSE)
  .JAGS_validate_runtime_setup(runtime_setup)
  .JAGS_validate_runtime_cache(runtime_cache)
  .JAGS_validate_runtime_report(runtime_report)
  .bt_check_sampler_declaration_arguments(sampler_gates, sampler_blocks)
  sampler_probabilities <- .bt_sampler_check_plan_arguments(sampler_joint, sampler_probabilities)
  check_bool(sampler_nested_weights, "sampler_nested_weights", allow_NA = FALSE)
  sampler_policy <- .bt_check_sampler_policy(sampler_policy)
  # The sampler policy (R/JAGS-sampler-policy.R): NULL changes nothing; "jags"
  # sets aside the sampler arguments (recorded as ignored), which are checked
  # above for type and syntax only: they are not used, so their references to
  # model nodes are not checked and their functions are not called; the rules
  # of "default" fill only what the caller left undeclared: the orbit sampler
  # of an eligible R-squared core (rule "r2_orbit", the declarations below)
  # and, with the mean-centering rule, the top-level parameterization of a
  # prior_random() that declares none.
  policy <- .bt_sampler_policy_plan(sampler_policy, sampler_gates, sampler_blocks, sampler_joint,
                                    sampler_probabilities, sampler_nested_weights)
  if(identical(policy$name, "jags")){
    sampler_gates          <- FALSE
    sampler_blocks         <- NULL
    sampler_joint          <- NULL
    sampler_probabilities  <- character()
    sampler_nested_weights <- FALSE
  }
  undeclared_parameterization <- .bt_sampler_policy_parameterization(policy$rules)
  check_list(formula_list, "formula_list", allow_NULL = TRUE)
  check_list(formula_data_list, "formula_data_list", allow_NULL = is.null(formula_list))
  check_list(formula_prior_list, "formula_prior_list", allow_NULL = is.null(formula_list))
  check_list(formula_random_prior_list, "formula_random_prior_list", allow_NULL = TRUE)
  check_list(formula_random_effects_compile_list, "formula_random_effects_compile_list", allow_NULL = TRUE)
  check_list(formula_scale_list, "formula_scale_list", allow_NULL = TRUE)
  .bt_validate_jags_formula_lists(
    formula_list = formula_list,
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list,
    formula_scale_list = formula_scale_list
  )
  if(!is.null(formula_random_prior_list)){
    for(parameter in names(formula_random_prior_list)){
      .bt_check_prior_random(formula_random_prior_list[[parameter]])
    }
  }
  if(!is.null(formula_random_effects_compile_list)){
    for(parameter in names(formula_random_effects_compile_list)){
      .bt_check_random_effects_compile(formula_random_effects_compile_list[[parameter]])
    }
  }
  if(!is.null(formula_list)){
    for(parameter in names(formula_list)){
      if((is.language(formula_list[[parameter]]) ||
          inherits(formula_list[[parameter]], "BayesTools_random_effects")) &&
         .has_random_effects(formula_list[[parameter]]) &&
         (is.null(formula_random_prior_list) || is.null(formula_random_prior_list[[parameter]]))){
        stop(
          "JAGS_fit() requires 'formula_random_prior_list' with a prior_random() object for formula random effects in parameter '",
          parameter,
          "'.",
          call. = FALSE
        )
      }
    }
  }

  # the names of the user, which must not be nodes that the fit generates
  user_names <- list(model_syntax = model_syntax, data = data, prior_list = prior_list)

  ### add formulas
  if(!is.null(formula_list)){

    # obtain settings for each formula (JAGS_formula(), whose random-effect
    # blocks also see the priors of the model's parameters and those of the
    # other formulas: whether a named SD multiplier or the external total of
    # an R-squared budget can be zero decides their parameterization; and
    # whose diluted R-squared budgets see them with the model data: the law of
    # a character multiplier decides the role of its term)
    fit_call <- sys.call()
    compile_formula <- function(parameter, model_prior_list, fixed_only = FALSE){
      .bt_JAGS_formula_report_call(.bt_JAGS_formula_compile(
        formula        = formula_list[[parameter]],
        parameter      = parameter,
        data           = formula_data_list[[parameter]],
        prior_list     = formula_prior_list[[parameter]],
        formula_scale  = if(!is.null(formula_scale_list)) formula_scale_list[[parameter]] else NULL,
        prior_random   = if(!is.null(formula_random_prior_list)) formula_random_prior_list[[parameter]] else NULL,
        random_effects_compile = if(!is.null(formula_random_effects_compile_list)) formula_random_effects_compile_list[[parameter]] else NULL,
        model_prior_list = model_prior_list,
        multiplier_data = if(is.null(data)) list() else data,
        undeclared_parameterization = undeclared_parameterization,
        fixed_only     = fixed_only), fit_call)
    }
    # the bound fixed-term priors of every formula (ordered metadata,
    # R-squared budgets), bound before any random-effect block is resolved,
    # so that neither the order of the formulas nor a cycle of formulas whose
    # blocks name each other's coefficients changes a decision. A formula is
    # bound after those its term multipliers name; the formulas of a cycle
    # read each other's declarations (.bt_formula_fixed_waves(),
    # .bt_formula_declared_priors()). The warnings and messages of this
    # binding are those of the compilation below, which raises them.
    fixed_priors <- list()
    fixed_references <- .bt_formula_fixed_references(names(formula_list), formula_prior_list, formula_list,
                                                       formula_data_list)
    if(length(formula_list) > 1L && (any(lengths(fixed_references) > 0L) ||
                                     any(vapply(formula_list, function(formula){
                                       (is.language(formula) || inherits(formula, "BayesTools_random_effects")) &&
                                         .has_random_effects(formula)
                                     }, logical(1))))){
      for(wave in .bt_formula_fixed_waves(fixed_references)){
        bound <- fixed_priors
        for(parameter in wave){
          declared_priors <- .bt_formula_declared_priors(
            formula_prior_list[setdiff(names(formula_prior_list), names(bound))], parameter, formula_list,
            formula_data_list)
          fixed_priors[[parameter]] <- suppressWarnings(suppressMessages(compile_formula(
            parameter, c(prior_list, do.call(c, unname(bound)), declared_priors), fixed_only = TRUE)))
        }
      }
    }
    # A formula is compiled after the formulas whose coefficients its blocks
    # name as SD multipliers (.bt_formula_compile_order()), so that it reads
    # their compiled priors; the formulas not yet compiled give their bound
    # fixed-term priors (their declarations when there is no other formula
    # to read). The result keeps the order of 'formula_list'.
    formula_output <- list()
    for(parameter in .bt_formula_compile_order(names(formula_list), formula_random_prior_list)){
      compiled_priors <- do.call(c, unname(lapply(formula_output, function(output) output[["prior_list"]])))
      uncompiled <- setdiff(names(formula_list), c(names(formula_output), parameter))
      other_priors <- if(length(fixed_priors) > 0L){
        do.call(c, unname(fixed_priors[uncompiled]))
      }else{
        .bt_formula_declared_priors(formula_prior_list[setdiff(names(formula_prior_list), names(formula_output))], parameter,
                                    formula_list, formula_data_list)
      }
      formula_output[[parameter]] <- compile_formula(parameter, c(prior_list, compiled_priors, other_priors))
    }
    formula_output <- formula_output[names(formula_list)]

    # the external totals of R-squared budgets are SD parameters of the model:
    # checked against 'prior_list', whose priors their records keep
    # (R/priors-R2-source.R)
    formula_output <- .bt_R2_source_bind(formula_output, prior_list, data, model_syntax)
    .bt_check_formula_node_clashes(formula_output, prior_list, add_parameters)
    .bt_R2_dilution_check_fit_names(formula_output, data, model_syntax, prior_list)
    formula_prior_output <- do.call(c, unname(lapply(
      formula_output,
      function(output) output[["prior_list"]]
    )))
    formula_add_parameters <- unique(unlist(lapply(
      formula_output,
      function(output) output[["add_parameters"]]
    )), use.names = FALSE)
    combined_prior_list <- .complete_factor_metadata_prior_list(c(
      formula_prior_output,
      prior_list
    ))
    # a 'data' entry of the user must not be data a formula generates (the
    # other names are checked against the fitted model below)
    .bt_check_generated_node_names(.bt_formula_generated_data(formula_output), .bt_user_node_names(data = data))
    expression_parameter_names <- c(
      JAGS_to_monitor(combined_prior_list),
      add_parameters,
      formula_add_parameters
    )
    for(parameter in names(formula_output)){
      formula_output[[parameter]]$formula_design <- .bt_formula_point_finalize(
        formula_output[[parameter]]$formula_design, combined_prior_list,
        formula_data_list[[parameter]], data, expression_parameter_names
      )
      formula_output[[parameter]]$formula_design <-
        .bt_formula_expression_finalize_design(
          design = formula_output[[parameter]]$formula_design,
          formula_data = formula_data_list[[parameter]],
          model_data = data,
          parameter_names = expression_parameter_names,
          forbidden_parameters = names(formula_output),
          context = paste0(
            "JAGS_fit() expression for parameter '", parameter, "'"
          )
        )
    }

    # merge with the rest of the input
    prior_list <- combined_prior_list
    formula_generated_data <- list()
    for(parameter in names(formula_output)){
      formula_generated_data <- .bt_formula_expression_merge_jags_data(
        formula_generated_data,
        formula_output[[parameter]][["data"]],
        context = "JAGS_fit() formula data"
      )
    }
    data <- .bt_formula_expression_merge_jags_data(
      formula_generated_data,
      data,
      context = "JAGS_fit() model data"
    )
    formula_syntax <- paste0(lapply(formula_output, function(output) output[["formula_syntax"]]), collapse = "")

    for(parameter in names(formula_output)){
      completed_scale <- .bt_formula_scale_finalize(
        formula_output[[parameter]]$formula_scale,
        design = formula_output[[parameter]]$formula_design,
        prior_list = prior_list, model_data = data, owner_scope = "fit"
      )
      formula_output[[parameter]]$formula_scale <- completed_scale
      formula_output[[parameter]]$formula_design$formula_scale <- completed_scale
    }
    # collect formula_scale information
    formula_scale_info <- lapply(formula_output, function(output) output[["formula_scale"]])
    formula_scale_info <- formula_scale_info[!sapply(formula_scale_info, is.null)]
    if(length(formula_scale_info) == 0) formula_scale_info <- NULL
    formula_design_info <- lapply(formula_output, function(output) output[["formula_design"]])
    formula_jags_modules <- unique(unlist(lapply(formula_output, function(output) output[["jags_modules"]])), use.names = FALSE)
    formula_required_packages <- unique(unlist(lapply(formula_output, function(output) output[["required_packages"]])), use.names = FALSE)

    # add the formula syntax to the model syntax
    opening_bracket <- .JAGS_model_block_opening(model_syntax)
    syntax_start    <- substr(model_syntax, 1, opening_bracket)
    syntax_end      <- substr(model_syntax, opening_bracket + 1, nchar(model_syntax))
    model_syntax    <- paste0(syntax_start, "\n", formula_syntax, "\n", syntax_end)
  }else{
    formula_scale_info <- NULL
    formula_design_info <- NULL
    formula_add_parameters <- character()
    formula_jags_modules <- character()
    formula_required_packages <- character()
  }

  # A parameter that a formula monitors for its own needs (the scalar SD source
  # of a random-effect block) and that 'prior_list' already samples is one
  # parameter: it is monitored through its prior. A user's 'add_parameters'
  # entry that repeats a prior is still refused below.
  if(length(formula_add_parameters) > 0L){
    formula_add_parameters <- formula_add_parameters[
      !.bt_jags_parameter_base(formula_add_parameters) %in%
        .bt_jags_parameter_base(c(names(prior_list), JAGS_to_monitor(prior_list)))
    ]
  }
  add_parameters <- unique(c(add_parameters, formula_add_parameters))
  jags_modules <- unique(c(jags_modules, formula_jags_modules))
  required_packages <- unique(c(required_packages, formula_required_packages))

  if(.JAGS_prior_list_uses_BayesTools_module(prior_list)){
    jags_modules <- unique(c(jags_modules, "BayesTools"))
    required_packages <- unique(c(required_packages, "BayesTools"))
  }
  if(is.null(formula_list)){
    prior_list <- .complete_factor_metadata_prior_list(prior_list)
  }
  nested_weights <- .bt_nested_weights_bind(
    prior_list, model_syntax, c(add_parameters, .bt_jags_parameter_base(sampler_probabilities)),
    sampler_nested_weights, data = data
  )
  prior_list <- nested_weights$prior_list
  # No name of the user may be an internal node that the formulas or the
  # priors of the fit generate: the priors are emitted once, after the
  # fit-local sampler binding, and the names of each entry are read from that
  # emission. (An empty 'add_parameters' name is refused before the priors are
  # emitted, as before; the other checks of 'add_parameters' follow the name
  # check.)
  .bt_validate_jags_add_parameters(add_parameters, prior_list = NULL)
  prior_syntax  <- .JAGS_prior_list_syntax(prior_list)
  formula_nodes <- .bt_formula_generated_nodes(if(!is.null(formula_list)) formula_output, prior_syntax)
  .bt_check_generated_node_names(
    .bt_generated_node_roots(if(!is.null(formula_list)) formula_output, prior_syntax, names(user_names$prior_list),
                             formula_nodes),
    .bt_user_node_names(user_names$model_syntax, user_names$data, user_names$prior_list)
  )
  if(!is.null(formula_list)){
    .bt_check_formula_parameter_priors(names(formula_output), prior_syntax, names(user_names$prior_list))
    # the nodes each formula references, recorded in its design; the combined
    # name map of the fit is built here once, so that a model it refuses is
    # refused before sampling
    .bt_check_formula_shared_allocations(formula_output)
    formula_defined_names <- .bt_formula_defined_names(formula_output, formula_nodes)
    formula_design_info <- .bt_formula_record_referenced_nodes(formula_design_info, formula_defined_names)
    .bt_check_formula_internal_sources(formula_design_info, formula_defined_names)
    .bt_parameter_coordinates_name_map(formula_design_info)
  }
  .bt_validate_jags_add_parameters(add_parameters, prior_list)

  backend_monitor <- .bt_add_backend_anchor(
    model_syntax = model_syntax,
    data = data,
    prior_list = prior_list,
    add_parameters = add_parameters,
    monitor = c(JAGS_to_monitor(prior_list), add_parameters)
  )
  model_syntax <- backend_monitor$model_syntax
  backend_anchor <- backend_monitor$backend_anchor
  if(autofit || check_readiness){
    .bt_convergence_validate_monitor_names(
      monitor = autofit_control[["monitor"]],
      monitored_names = backend_monitor$monitor
    )
  }

  # the model text with the prior relations, before the sampler markers
  prior_model_text <- .JAGS_add_priors_emitted(model_syntax, prior_syntax)
  .bt_check_improper_random_sd_sources(formula_design_info, prior_list, prior_model_text)
  .bt_check_random_sd_source_support(formula_design_info, prior_list)
  # "jags" refuses sampler markers that the caller wrote into the model syntax
  if(identical(policy$name, "jags")){
    .bt_sampler_policy_check_markers(prior_model_text)
  }

  # Sampler declarations: marker nodes in the final model text and their data.
  # The markers are known only here, so the module requirement is added before
  # packages and modules are loaded (workers included).
  sampler_declarations <- .bt_sampler_declarations(
    model_text = prior_model_text,
    data = data,
    prior_list = prior_list,
    add_parameters = add_parameters,
    sampler_gates = sampler_gates,
    sampler_blocks = sampler_blocks,
    r2_orbit = .bt_r2_orbit_enabled(policy),
    formula_parameters = names(formula_design_info)
  )
  # Package and readout markers are terminal. Gate analysis above concerns
  # dependencies in the scientific model.
  sampler_declarations <- .bt_sampler_apply_plan(sampler_declarations, backend_monitor$monitor,
    prior_list, formula_design_info, data, sampler_joint, sampler_probabilities, jags_modules)
  if(!is.null(nested_weights$status)){
    sampler_declarations$declarations$nested_weights <- nested_weights$status
  }
  if(sampler_declarations$uses_module){
    jags_modules <- unique(c(jags_modules, "BayesTools"))
    required_packages <- unique(c(required_packages, "BayesTools"))
  }

  ### create the model call
  model_call <- list(
    model     = sampler_declarations$model,
    data      = sampler_declarations$data,
    inits     = .JAGS_fit_inits(prior_list, chains = chains, seed = seed),
    monitor   = backend_monitor$monitor,
    adapt     = adapt,
    burnin    = burnin,
    sample    = sample,
    thin      = thin,
    silent    = silent
  )
  probability_plan <- sampler_declarations$declarations$probabilities
  if(length(probability_plan)){
    model_call$probability_plan <- probability_plan
  }

  # Configure the actual backend topology, including automatic extensions.
  cl <- NULL
  runtime_started <- FALSE
  if(parallel){
    cl <- .JAGS_runtime_cluster_start(
      cores = min(cores, chains), chains = chains,
      packages = unique(c(required_packages, "BayesTools")), runtime_setup = runtime_setup,
      jags_modules = jags_modules, warn = !silent,
      worker_output = worker_output
    )
    on.exit(.JAGS_runtime_cluster_stop(cl), add = TRUE)
    .JAGS_run_runtime_cache(runtime_cache, "restore", chains, cl)
    model_call$cl <- cl
  }else{
    on.exit(.JAGS_finish_runtime_setup(
      if(runtime_started) runtime_setup else NULL, chains), add = TRUE)
    .JAGS_require_packages(required_packages)
    .JAGS_load_modules(jags_modules, warn = !silent)
    runtime_started <- TRUE
    .JAGS_run_runtime_setup(runtime_setup, chains)
    .JAGS_run_runtime_cache(runtime_cache, "restore", chains)
  }

  if(!is.null(seed)){
    set.seed(seed)
  }

  start_time <- .bt_autofit_clock()
  max_time_exceeded <- function(){
    elapsed <- .bt_autofit_elapsed(start_time, autofit_control[["max_time"]])
    !is.null(elapsed) && elapsed[["time"]] > autofit_control[["max_time"]][["time"]]
  }
  restart_warnings <- character()
  # incomplete-adaptation warnings of the backend runs that the fit keeps
  adaptation_warnings <- character()
  # the warning of chains that were not ready at the end of burn-in
  burnin_warnings <- character()
  adaptation <- .bt_adaptation_record(adapt)
  # the runtime reports of the backend runs that the fit keeps
  reports <- .bt_runtime_reports_empty()
  report_run <- function(result){
    reports <<- .bt_runtime_report_after_run(reports, runtime_report, result,
      chains, if(parallel) cl else NULL)
  }
  # set while the readiness check assesses a block of burn-in
  assessing <- FALSE
  # the fitting attempts run (the initial fit and its restarts)
  attempts <- 0L
  run_initial <- function(call){
    attempts <<- attempts + 1L
    assessing <<- FALSE
    run <- withRestarts(
      .bt_collect_adaptation_warnings(.JAGS_run_backend(.bt_rjags_fit, call)),
      BayesTools_jasp_progress_error = function(e, ran){
        if(ran) report_run(e)
        stop(e)
      })
    report_run(run$value)
    # an improper prior without data below it, which JAGS found in the
    # compiled graph: a refusal of the model that new initial values cannot
    # repair
    .bt_improper_backend_stop(run$value, prior_list)
    # An error of the readiness check itself (such as a convergence monitor
    # that the fitted columns do not contain) is not a sampler failure that
    # new initial values could repair.
    if(assessing){
      stop(run$value)
    }
    if(!inherits(run$value, "error")){
      adaptation_warnings <<- run$warnings
      # only the attempt that the fit keeps warns
      burnin_warnings <<- .bt_burnin_warn(attr(run$value, "burnin_check", exact = TRUE))
    }
    run$value
  }
  # Keep generated observations fixed when a new set of chain inits is tried.
  prepared <- tryCatch(.bt_rjags_realize_data(model_call$model, model_call$data,
    model_call$inits[[1L]][[".RNG.seed"]], model_call$monitor), error = identity)
  if(!inherits(prepared, "error")){
    model_call[c("model", "data")] <- prepared
  }
  # A BUGS data block can generate observations. Determine convergence roles
  # from the actual sampled model and its realized, fully observed inputs.
  sampling_model <- model_call$model
  data_names <- names(model_call$data)[vapply(model_call$data, function(x) !anyNA(x), logical(1))]
  # The convergence roles of the fitted coordinates, as the parameter map
  # stores them, give the selection of the readiness check and of automatic
  # fitting. The coordinates are built once, from the first columns the
  # backend returns, and again only for different columns.
  coordinates_cache <- NULL
  fit_coordinates <- function(columns){
    if(is.null(coordinates_cache) || !identical(coordinates_cache$columns, columns)){
      coordinates_cache <<- list(
        columns = columns,
        coordinates = .bt_build_parameter_coordinates(
          columns = columns,
          monitor_names = model_call$monitor,
          prior_list = prior_list,
          formula_design = formula_design_info,
          formula_scale = formula_scale_info,
          backend_anchor = backend_anchor,
          add_parameters = add_parameters,
          model_syntax = sampling_model,
          data_names = data_names
        )
      )
    }
    coordinates_cache$coordinates
  }
  if(check_readiness){
    model_call$readiness <- list(
      # in draws, taken every 'thin' iterations
      block           = as.integer(readiness_block),
      burnin_max_Rhat = burnin_max_Rhat,
      burnin_extend   = burnin_settings[["burnin_extend"]],
      max_extensions  = if(autofit) burnin_settings[["burnin_max_extend"]] else 0,
      # the burn-in iterations that keep the public iteration number of the
      # last retained draw within the integer range of the draw geometry
      extension_room  = .Machine$integer.max - .JAGS_last_iteration(adapt, burnin, sample, thin),
      autofit         = autofit,
      time_exceeded   = max_time_exceeded,
      assess          = function(draws){
        assessing <<- TRUE
        values <- .bt_burnin_block_Rhat(
          block = draws,
          coordinates = fit_coordinates(colnames(draws[[1L]])),
          prior_list = prior_list,
          monitor = autofit_control[["monitor"]],
          check_indicators = autofit_control[["check_indicators"]]
        )
        assessing <<- FALSE
        values
      }
    )
  }
  if(inherits(prepared, "error")){
    # the data block of the model, run before the first attempt
    fit <- .bt_fit_phase_mark(prepared, "compile")
    report_run(fit)
  }else if(isTRUE(dots[["is_JASP"]])){
    prefix <- dots[["is_JASP_prefix"]]
    model_call$jasp_prefix <- if(is.null(prefix)) "" else paste0(prefix, ": ")
    model_call$retain_workers <- autofit
    fit <- run_initial(model_call)
  }else{
    if(is.null(autofit_control[["restarts"]])){
      fit <- run_initial(model_call)
    }else{
      for(i in 1:autofit_control[["restarts"]]){
        fit <- run_initial(model_call)
        if(!inherits(fit, "error")){
          break
        }else if(inherits(fit, c("BayesTools_JAGS_worker_connection_error",
                                "BayesTools_sampler_probabilities_error"))){
          break
        }else if(i < autofit_control[["restarts"]]){
          restart_warnings <- c(
            restart_warnings,
            paste0(
              "JAGS fitting attempt ", i, " failed and was restarted: ",
              conditionMessage(fit), "."
            )
          )
          if(!silent){
            warning(
              restart_warnings[[length(restart_warnings)]],
              call. = FALSE,
              immediate. = TRUE
            )
          }
          # restart with different inits, seeded from the restart-seed stream;
          # every chain starts in the first maximal configuration of a
          # diluted R-squared budget, in case the likelihood rules out
          # another of its spread starts (.bt_R2_core_inits())
          restart_seed <- if(!is.null(seed)) .JAGS_restart_seeds(seed, i)[[i]]
          model_call$inits <- .JAGS_fit_inits(prior_list, chains = chains, seed = restart_seed, spread_starts = FALSE)
        }
      }
    }
  }



  if(inherits(fit, "error")){
    # the JASP path runs one attempt, without restarts
    fit <- .bt_fit_error(fit, attempts, restarts = !isTRUE(dots[["is_JASP"]]),
                         formula_design = formula_design_info)
  }

  if(inherits(fit, "error") & !silent)
    warning(paste0("The model estimation failed with the following error: ", fit$message), immediate. = TRUE)

  extension_failed <- FALSE
  last_valid_runtime_state <- NULL
  last_valid_capture_warnings <- character()
  captured_after_success <- FALSE

  if(autofit && !inherits(fit, "error")){

    # An unsuccessful first extension must retain the cache belonging to the
    # initial valid fit, before the backend has a chance to mutate it.
    captured <- .JAGS_capture_runtime_cache(
      runtime_cache, chains, if(parallel) cl else NULL)
    last_valid_runtime_state <- captured$state
    last_valid_capture_warnings <- captured$warnings
    captured_after_success <- TRUE

    autofit_coordinates <- function(fit){
      fit_coordinates(colnames(.extract_posterior_samples(fit, as_list = FALSE)))
    }
    # Fitting stops once every diagnostic that can be assessed meets the
    # criteria, also when others are not assessable, and then warns about
    # those (.bt_autofit_check()). sample_extend = "auto" sizes each extension
    # from the diagnostics of the failed check, which then assesses every
    # selected quantity.
    auto_extend <- identical(autofit_control[["sample_extend"]], "auto")
    autofit_converged <- function(fit){
      .bt_autofit_check(fit, autofit_coordinates(fit), prior_list, autofit_control)
    }
    converged <- autofit_converged(fit)
    itteration <- 1
    last_valid_fit <- fit

    if(!converged && isTRUE(dots[["is_JASP"]]))
      .JASP_progress_bar_start(n = if (!is.null(autofit_control[["max_extend"]])) autofit_control[["max_extend"]] else 10, label = paste0(if(!is.null(dots[["is_JASP_prefix"]])) paste0(dots[["is_JASP_prefix"]], ": "), "Extending the model (autofit)"))

    while(!converged){

      elapsed <- .bt_autofit_elapsed(start_time, autofit_control[["max_time"]])
      stop_constraint <- if(!is.null(elapsed) && elapsed[["time"]] > autofit_control[["max_time"]][["time"]]){
        "max_time"
      }else if(!is.null(autofit_control[["max_extend"]]) && itteration > autofit_control[["max_extend"]]){
        "max_extend"
      }
      if(is.null(stop_constraint) && auto_extend){
        # at most what the time left allows at the rate of the draws so far;
        # the clock started before the initial run, so the rate includes its
        # adaptation and burn-in
        time_cap <- .bt_autofit_time_cap(autofit_control[["max_time"]], elapsed[["secs"]],
          draws = NROW(fit[["mcmc"]][[1L]]))
        if(time_cap < 100){
          stop_constraint <- "max_time"
        }
      }
      if(!is.null(stop_constraint)){
        warning_message <- paste0("The automatic model fitting was terminated due to the '", stop_constraint, "' constraint.")
        fit <- .bt_append_fit_warnings(fit, warning_message)
        if(!silent){
          warning(warning_message, immediate. = TRUE)
        }
        break
      }

      sample_extend <- if(auto_extend){
        min(.bt_autofit_extension_size_from(converged, fit, autofit_control), time_cap,
          .bt_autofit_iteration_cap(thin))
      }else{
        autofit_control[["sample_extend"]]
      }
      # for a fit of this call the public iteration numbers already imply the
      # bound on 'adapt'; it is passed as in JAGS_extend()
      if(!.bt_extension_fits_iterations(fit, sample_extend, adapt)){
        warning_message <- .bt_iteration_limit_message(sample_extend)
        fit <- .bt_append_fit_warnings(fit, warning_message)
        if(!silent){
          warning(warning_message, immediate. = TRUE)
        }
        break
      }
      run <- .bt_run_extension(fit, sample = sample_extend,
        adapt = adapt, cl = cl, silent = silent)
      extension <- run$extension
      report_run(extension)

      if(inherits(extension, "error")){
        warning_message <- paste0(
          "The model extension failed; returning the last valid fit. ",
          "Backend error: ",
          conditionMessage(extension)
        )
        fit <- .bt_append_fit_warnings(last_valid_fit, warning_message)
        extension_failed <- TRUE
        warning(
          warning_message,
          call. = FALSE,
          immediate. = TRUE
        )
        break
      }

      fit <- extension
      last_valid_fit <- fit
      adaptation <- .bt_adaptation_add_extension(adaptation, adapt, run$rebuilt)
      adaptation_warnings <- c(adaptation_warnings, run$warnings)
      captured <- .JAGS_capture_runtime_cache(
        runtime_cache, chains, if(parallel) cl else NULL)
      last_valid_runtime_state <- captured$state
      last_valid_capture_warnings <- captured$warnings
      captured_after_success <- TRUE

      converged <- autofit_converged(fit)
      itteration <- itteration + 1

      if(isTRUE(dots[["is_JASP"]]))
        .JASP_progress_bar_tick()
    }
    .bt_autofit_warn_not_assessable(converged, silent)
  }

  # add information to the fitted object
  if(!inherits(fit, "error")){
    fit[["live_model"]] <- NULL
  }
  attr(fit, "prior_list")   <- prior_list
  attr(fit, "model_syntax") <- model_syntax
  attr(fit, "add_parameters") <- add_parameters
  attr(fit, "required_packages") <- required_packages
  attr(fit, "jags_modules") <- jags_modules
  attr(fit, "runtime_setup") <- runtime_setup
  attr(fit, "backend_anchor") <- backend_anchor
  if(!inherits(fit, "error") && !is.null(fit$samplers) &&
     NROW(sampler_declarations$declarations$gates) > 0L){
    sampler_declarations$declarations$gate_claims <- .bt_sampler_fit_gate_claims(
      sampler_declarations$declarations$gates, prior_list, fit)
  }
  if(!is.null(sampler_declarations$declarations$r2_orbit)){
    sampler_declarations$declarations$r2_orbit <- .bt_r2_orbit_record(
      sampler_declarations$declarations$r2_orbit, attr(fit, "r2_orbit_report", exact = TRUE))
  }
  attr(fit, "r2_orbit_report") <- NULL
  attr(fit, "sampler_declarations") <- sampler_declarations$declarations
  if(!is.null(policy)){
    attr(fit, "sampler_policy") <- .bt_sampler_policy_record(
      policy, .bt_sampler_policy_choices(policy, formula_random_prior_list, formula_design_info,
                                         sampler_declarations$declarations$r2_orbit))
  }
  if(!inherits(fit, "error")){
    attr(fit, "adaptation") <- adaptation
    fit <- .bt_append_fit_warnings(fit, c(restart_warnings, adaptation_warnings, burnin_warnings))
  }
  if(!is.null(formula_scale_info)){
    # Keep formula_scale as a nested list keyed by parameter name
    # Each element contains the scaling info for that parameter's predictors
    attr(fit, "formula_scale") <- formula_scale_info
  }
  if(!is.null(formula_design_info)){
    attr(fit, "formula_design") <- formula_design_info
  }

  fit <- .bt_attach_parameter_map(
    fit,
    monitor_names = model_call$monitor,
    model_syntax = sampling_model,
    data_names = data_names
  )
  fit <- .bt_attach_draw_geometry(fit)
  fit <- .bt_attach_fit_contract(fit)

  attr(fit, "runtime_cache") <- runtime_cache
  attr(fit, "runtime_report") <- runtime_report
  if(!inherits(fit, "error")){
    if(isTRUE(extension_failed) || isTRUE(captured_after_success)){
      attr(fit, "runtime_state") <- last_valid_runtime_state
      fit <- .bt_append_fit_warnings(fit, last_valid_capture_warnings)
    }else{
      captured <- .JAGS_capture_runtime_cache(
        runtime_cache, chains, if(parallel) cl else NULL)
      attr(fit, "runtime_state") <- captured$state
      fit <- .bt_append_fit_warnings(fit, captured$warnings)
    }
    attr(fit, "runtime_report_values") <- .JAGS_runtime_report_value(reports$runs)
    fit <- .bt_append_fit_warnings(fit, reports$warnings)
  }
  return(fit)
}

.bt_validate_jags_formula_list_names <- function(x, name){

  if(length(x) == 0L){
    return(invisible(TRUE))
  }

  x_names <- names(x)
  if(is.null(x_names) || length(x_names) != length(x) ||
     anyNA(x_names) || any(!nzchar(x_names))){
    stop(
      "The '", name, "' argument must be a fully named list.",
      call. = FALSE
    )
  }
  if(anyDuplicated(x_names)){
    duplicate_names <- unique(x_names[duplicated(x_names)])
    stop(
      "The '", name, "' argument must not contain duplicate names ('",
      paste(duplicate_names, collapse = "', '"),
      "').",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.bt_validate_jags_formula_lists <- function(
    formula_list,
    formula_data_list,
    formula_prior_list,
    formula_random_prior_list,
    formula_random_effects_compile_list,
    formula_scale_list){

  .bt_validate_jags_formula_list_names(formula_list, "formula_list")
  formula_names <- names(formula_list)
  companion_lists <- list(
    formula_data_list = formula_data_list,
    formula_prior_list = formula_prior_list,
    formula_random_prior_list = formula_random_prior_list,
    formula_random_effects_compile_list = formula_random_effects_compile_list,
    formula_scale_list = formula_scale_list
  )

  for(name in names(companion_lists)){
    x <- companion_lists[[name]]
    if(length(x) == 0L){
      next
    }
    if(length(formula_names) == 0L){
      stop(
        "The '", name, "' argument cannot be supplied without 'formula_list'.",
        call. = FALSE
      )
    }
    .bt_validate_jags_formula_list_names(x, name)
    unrecognized <- setdiff(names(x), formula_names)
    if(length(unrecognized) > 0L){
      stop(
        "The '", paste(unrecognized, collapse = "', '"),
        "' objects are not recognized by the '", name, "' argument.",
        call. = FALSE
      )
    }
  }

  for(name in c("formula_data_list", "formula_prior_list")){
    missing <- setdiff(formula_names, names(companion_lists[[name]]))
    if(length(missing) > 0L){
      stop(
        "The '", paste(missing, collapse = "', '"),
        "' objects are missing in the '", name, "' argument.",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

# JAGS node names of the formula coefficients must be unique across the
# formulas and the model's own 'prior_list'. Different formula parameters and
# terms can generate the same node name (formula 'a' with term 'b_x' and
# formula 'a_b' with term 'x' both define 'a_b_x'); the clash is reported by
# the formula parameters and terms that generate it. The names that the
# random-effect split of an R-squared budget generates (its nodes, and its
# marginal R-squared, a parameter of the fit; .bt_R2_random_generated_names())
# also must not be the root of an indexed 'prior_list' entry, and the marginal
# R-squared not that of an 'add_parameters' entry; their clashes stop with
# BayesTools_R2_invalid. A clash of a name of the user (a 'prior_list' or
# 'add_parameters' entry) with a generated name also carries the class of the
# generated-node check (.bt_generated_node_name_stop()).
.bt_check_formula_node_clashes <- function(formula_output, prior_list = NULL, add_parameters = NULL){

  generated_names <- lapply(formula_output, .bt_R2_random_generated_names)
  owners <- do.call(rbind, c(
    lapply(names(formula_output), function(parameter){
      nodes <- names(formula_output[[parameter]][["prior_list"]])
      if(length(nodes) == 0L){
        return(NULL)
      }
      name_map <- formula_output[[parameter]][["formula_design"]][["name_map"]]
      terms <- name_map$term[match(nodes, name_map$jags_name)]
      terms[is.na(terms)] <- nodes[is.na(terms)]
      # the generated constants of diluted R-squared budgets are data nodes
      # of the formula
      constants <- .bt_R2_dilution_constant_names(formula_output[[parameter]][["prior_list"]])
      out <- data.frame(
        node   = c(nodes, constants),
        owner  = c(paste0("formula parameter '", parameter, "' (term '", terms, "')"),
                   if(length(constants) > 0L) paste0("formula parameter '", parameter,
                     "' (the constants of the diluted R-squared budget '", names(constants), "')")),
        R2     = rep(FALSE, length(nodes) + length(constants)),
        source = NA_character_,
        label  = c(nodes, constants),
        stringsAsFactors = FALSE
      )
      generated <- generated_names[[parameter]]
      if(is.null(generated)){
        return(out)
      }
      listed <- match(out$node, generated$node[generated$listed])
      out$owner[!is.na(listed)] <- generated$owner[generated$listed][listed[!is.na(listed)]]
      out$R2[!is.na(listed)] <- TRUE
      rbind(out, data.frame(node = generated$node[!generated$listed], owner = generated$owner[!generated$listed],
                            R2 = TRUE, source = NA_character_, label = generated$node[!generated$listed],
                            stringsAsFactors = FALSE))
    }),
    list(data.frame(
      node   = as.character(names(prior_list)),
      owner  = rep("'prior_list'", length(prior_list)),
      R2     = rep(FALSE, length(prior_list)),
      source = rep("prior_list", length(prior_list)),
      label  = as.character(names(prior_list)),
      stringsAsFactors = FALSE
    ))
  ))
  R2_nodes <- owners$node[owners$R2]
  if(length(R2_nodes) > 0L){
    entries <- as.character(names(prior_list))
    roots <- trimws(.bt_jags_parameter_base(entries))
    indexed <- roots != entries & roots %in% R2_nodes
    catalog <- unlist(lapply(generated_names, function(generated) generated$node[generated$catalog]), use.names = FALSE)
    monitored <- unique(trimws(.bt_jags_parameter_base(as.character(add_parameters))))
    monitored <- monitored[monitored %in% catalog]
    owners <- rbind(owners, data.frame(
      node   = c(roots[indexed], monitored),
      owner  = c(sprintf("the 'prior_list' entry '%s'", entries[indexed]),
                 rep("'add_parameters'", length(monitored))),
      R2     = rep(FALSE, sum(indexed) + length(monitored)),
      source = c(rep("prior_list", sum(indexed)), rep("add_parameters", length(monitored))),
      label  = c(entries[indexed], monitored),
      stringsAsFactors = FALSE
    ))
  }
  clashes <- unique(owners$node[duplicated(owners$node)])
  if(length(clashes) == 0L){
    return(invisible(TRUE))
  }
  # the error of the 'reported' clashes of the message: when one of them is a
  # clash of a name of the user with a generated name, the first such clash
  # gives the fields of the generated-node condition, which keeps the classes
  # of this check (BayesTools_R2_invalid for R-squared names, simpleError
  # otherwise)
  clash_stop <- function(message, reported, R2 = FALSE){
    for(node in reported){
      rows <- owners[owners$node == node, , drop = FALSE]
      if(any(!is.na(rows$source)) && any(is.na(rows$source))){
        user <- which(!is.na(rows$source))[[1L]]
        .bt_generated_node_name_stop(message, name = rows$label[[user]], source = rows$source[[user]],
          owner = rows$owner[[which(is.na(rows$source))[[1L]]]],
          class = if(R2) c("BayesTools_R2_invalid", "BayesTools_R2_condition"), parent = if(!R2) "simpleError")
      }
    }
    if(R2){
      .bt_R2_stop(message)
    }
    stop(message, call. = FALSE)
  }
  R2_clashes <- clashes[clashes %in% R2_nodes]
  if(length(R2_clashes) > 0L){
    message <- paste0(paste(vapply(R2_clashes, function(node){
      paste0(paste(owners$owner[owners$node == node], collapse = " and "), " use the same name '", node, "'")
    }, character(1)), collapse = "; "), ". Rename the R-squared budget entry, a formula parameter or predictor, ",
    "or the other parameter so that the names differ.")
    clash_stop(paste0(toupper(substr(message, 1L, 1L)), substring(message, 2L)), R2_clashes, R2 = TRUE)
  }
  messages <- vapply(clashes, function(node){
    node_owners <- owners$owner[owners$node == node]
    paste0(
      paste(node_owners, collapse = " and "),
      " define the same JAGS node '", node, "'"
    )
  }, character(1))
  clash_stop(paste0(
    paste(messages, collapse = "; "),
    ". Rename a formula parameter or predictor so that the node names differ."
  ), clashes)
}

# The internal roots of a fit: the base names of the nodes that BayesTools
# generates for it, which no name of the user may define
# (.bt_check_generated_node_names()), with what generates each ('owner'). They
# are the nodes each formula generates ('formula_nodes',
# .bt_formula_generated_nodes()), the names that the prior syntax of each
# entry of the user's 'prior_list' ('user_priors') defines (the entry's own
# name excluded), and the names of the random-effect splits of R-squared
# budgets that no emitted syntax defines. The formula parameters and the names
# of their prior-list entries (the coefficients) are no internal roots: the
# user reads them by contract, and JAGS decides their definitions. The names
# are the left-hand sides of the
# emitted syntax (.bt_jags_syntax_defined_names()), so a new generator needs
# no registration.
.bt_generated_node_roots <- function(formula_output = NULL, prior_syntax = NULL, user_priors = character(),
                                     formula_nodes = .bt_formula_generated_nodes(formula_output, prior_syntax)){

  rows <- .bt_formula_generated_data(NULL)
  add <- function(nodes, keep = rep(TRUE, length(nodes$node))){
    rows$node  <<- c(rows$node, nodes$node[keep])
    rows$owner <<- c(rows$owner, nodes$owner[keep])
    rows$data  <<- c(rows$data, nodes$data[keep])
    rows$value <<- c(rows$value, nodes$value[keep])
  }

  for(nodes in formula_nodes){
    add(nodes, !nodes$R2)
  }
  for(name in intersect(user_priors, names(prior_syntax[["pieces"]]))){
    add(.bt_prior_piece_nodes(prior_syntax, name, paste0("the prior of the 'prior_list' entry '", name, "'")))
  }
  for(nodes in formula_nodes){
    add(nodes, nodes$R2 & !nodes$node %in% rows$node)
  }

  # the names that the user chose or reads by contract
  contract <- c(names(formula_output), unlist(lapply(formula_output, function(output){
    trimws(.bt_jags_parameter_base(names(output[["prior_list"]])))
  }), use.names = FALSE))
  internal <- !rows$node %in% contract
  lapply(rows, function(column) column[internal])
}

# The nodes that each formula of a fit generates in the fitted model, by
# formula parameter ('owner' what generates each, 'data' TRUE with 'value' the
# data for its generated data): the left-hand sides of its formula syntax, its
# generated data, the left-hand sides of the piece of the model-wide prior
# syntax ('prior_syntax', .JAGS_prior_list_syntax(), whose 'pieces' are the
# syntax of each entry) of each entry of its prior list (the entry's own name
# excluded), and ('R2' TRUE) the names of the random-effect splits of its
# R-squared budgets (.bt_R2_random_generated_names()) except the marginal
# R-squared, a quantity of the parameter catalog and no JAGS node. A shared
# ordered allocation is in the piece of the first entry that declares it
# only. The reserved names of the fit (.bt_generated_node_roots()) and the
# nodes each formula defines (.bt_formula_defined_names()) read this list.
.bt_formula_generated_nodes <- function(formula_output, prior_syntax){

  out <- lapply(names(formula_output), function(parameter){
    output <- formula_output[[parameter]]
    owner  <- paste0("the formula for '", parameter, "'")
    data   <- output[["data"]]
    nodes  <- c(
      list(.bt_generated_nodes(.bt_jags_syntax_defined_names(output[["formula_syntax"]]), owner),
           .bt_generated_nodes(names(data), paste0(owner, " (its data)"), data = TRUE, value = data)),
      lapply(intersect(names(output[["prior_list"]]), names(prior_syntax[["pieces"]])), function(name){
        .bt_prior_piece_nodes(prior_syntax, name, paste0("the prior of '", name, "' in ", owner))
      })
    )
    R2 <- .bt_R2_random_generated_names(output)
    if(!is.null(R2)){
      R2 <- R2[!R2$catalog, , drop = FALSE]
      nodes[[length(nodes) + 1L]] <- .bt_generated_nodes(R2$node, R2$owner, R2 = TRUE)
    }
    .bt_generated_nodes_bind(nodes)
  })
  stats::setNames(out, names(formula_output))
}

# Generated-node rows (.bt_formula_generated_nodes()), without empty names.
.bt_generated_nodes <- function(node, owner, data = FALSE, value = vector("list", length(node)), R2 = FALSE){

  node <- as.character(node)
  keep <- nzchar(node)
  list(
    node  = node[keep],
    owner = rep_len(as.character(owner), length(node))[keep],
    data  = rep(data, sum(keep)),
    value = unname(as.list(value))[keep],
    R2    = rep(R2, sum(keep))
  )
}

.bt_generated_nodes_bind <- function(nodes){

  out <- .bt_generated_nodes(character(), character())
  for(part in nodes){
    for(column in names(out)){
      out[[column]] <- c(out[[column]], part[[column]])
    }
  }
  out
}

# The nodes that the piece of the prior syntax of the entry 'name' defines,
# the entry's own name excluded.
.bt_prior_piece_nodes <- function(prior_syntax, name, owner){

  defined <- .bt_jags_syntax_defined_names(prior_syntax[["pieces"]][[name]])
  .bt_generated_nodes(setdiff(defined, trimws(.bt_jags_parameter_base(name))), owner)
}

# The nodes each formula of a fit defines in the fitted model, by formula
# parameter: the nodes it generates ('formula_nodes',
# .bt_formula_generated_nodes()), its parameter (the linear predictor), and
# the base names of the entries of its prior list (its coefficients, among
# others). A node of its name map outside this set is a node it references
# (.bt_formula_record_referenced_nodes()).
.bt_formula_defined_names <- function(formula_output, formula_nodes){

  out <- lapply(names(formula_output), function(parameter){
    unique(c(parameter, trimws(.bt_jags_parameter_base(names(formula_output[[parameter]][["prior_list"]]))),
             formula_nodes[[parameter]]$node))
  })
  stats::setNames(out, names(formula_output))
}

# The record of the nodes each formula references (JAGS_fit(), once the prior
# syntax of the fit exists): the field 'referenced_nodes' of each design, the
# names of its own name map that the formula does not define in the fitted
# model ('defined', .bt_formula_defined_names()), absent when there are none
# (a design without the record references nothing, so the design of a formula
# without references is the design that JAGS_formula_draws() compiles for it,
# as before). Each formula is compiled alone, so its map also lists the nodes it only references, as rows whose
# shape does not tell them from its own; the combined name map of the fit
# reads the record (.bt_parameter_coordinates_name_map()). The only nodes a
# map references are the external random-effect SD sources its design
# declares (a model parameter, or a node of another formula); another name
# would come from a generator that the definitions miss, an internal error
# rather than a reference.
.bt_formula_record_referenced_nodes <- function(formula_design, defined){

  for(parameter in names(formula_design)){
    design     <- formula_design[[parameter]]
    referenced <- setdiff(design$name_map$jags_name, defined[[parameter]])
    sources    <- trimws(.bt_jags_parameter_base(.bt_random_external_sd_source_names(
      list(design[["random_effects"]], design[["random_allocations"]]))))
    unexpected <- setdiff(referenced, sources)
    if(length(unexpected) > 0L){
      stop("Internal error: the name map of the formula for '", parameter, "' lists the node '", unexpected[[1L]],
           "', which the formula neither defines nor declares as a random-effect SD source.", call. = FALSE)
    }
    if(length(referenced) > 0L){
      formula_design[[parameter]][["referenced_nodes"]] <- referenced
    }
  }
  formula_design
}

# A node that several formulas reference and none lists as its own node is a
# model parameter in the combined name map of the fit, without a row. A node
# that a formula defines without listing it in its map (an internal node,
# such as a scale that a prior emits without monitoring it) is not one: as
# the SD source of the blocks of several formulas it is refused, with the
# node and the formula that defines it.
.bt_check_formula_internal_sources <- function(formula_design, defined){

  referenced <- unlist(lapply(formula_design, function(design) design[["referenced_nodes"]]), use.names = FALSE)
  shared <- unique(referenced[duplicated(referenced)])
  listed <- unlist(lapply(formula_design, function(design){
    setdiff(design$name_map$jags_name, design[["referenced_nodes"]])
  }), use.names = FALSE)
  for(node in setdiff(shared, listed)){
    owners <- names(defined)[vapply(defined, function(names) node %in% names, logical(1))]
    if(length(owners) == 0L){
      next
    }
    users <- names(formula_design)[vapply(formula_design, function(design) node %in% design[["referenced_nodes"]], logical(1))]
    stop(errorCondition(
      paste0("The random-effect SD source '", node, "' of the formulas for '", paste(users, collapse = "' and '"),
             "' is an internal node of the formula for '", owners[[1L]], "', which is unavailable as a source ",
             "of several formulas. Use a parameter of 'prior_list', or a coefficient of a formula, as the source."),
      class = c("BayesTools_random_sd_source_unavailable", "BayesTools_random_effects_error"),
      source = node,
      formula = owners[[1L]],
      call = NULL
    ))
  }
  invisible(TRUE)
}

# Priors of two formulas that share an ordered allocation (prior_ordered()
# with one 'id' on one ordered factor, the keys the formulas declare) are
# unavailable when the allocation is a Dirichlet node: the prior syntax of the
# fit emits it once, in the piece of the first formula, and the coefficient
# densities of each formula read its own prior list. A fixed allocation emits
# no node. Entries of one formula, or a formula and the model's 'prior_list',
# may share one allocation.
.bt_check_formula_shared_allocations <- function(formula_output){

  owners  <- list()
  records <- list()
  for(parameter in names(formula_output)){
    for(prior in formula_output[[parameter]][["prior_list"]]){
      if(!is.prior.ordered(prior) || is.prior.mixture(prior) || is.null(attr(prior, "ordered_metadata", exact = TRUE))){
        next
      }
      for(record in .prior_ordered_metadata(prior)$allocations){
        if(identical(record$spec$type, "dirichlet")){
          owners[[record$key]]  <- unique(c(owners[[record$key]], parameter))
          records[[record$key]] <- record
        }
      }
    }
  }
  for(key in names(owners)[lengths(owners) > 1L]){
    .bt_ordered_stop(paste0(
      "The ordered allocation of the factor '", records[[key]]$factor, "' with the 'id' \"", records[[key]]$id,
      "\" is shared by the priors of the formulas for '", paste(owners[[key]], collapse = "' and '"),
      "', which is unavailable. Give the prior_ordered() of each formula its own 'id'."
    ), "BayesTools_ordered_unavailable")
  }
  invisible(TRUE)
}

# The generated data of the formulas, as .bt_generated_node_roots() lists
# them, for the check of the model 'data' before the data are merged.
.bt_formula_generated_data <- function(formula_output){

  rows <- list(node = character(), owner = character(), data = logical(), value = list())
  for(parameter in names(formula_output)){
    data <- formula_output[[parameter]][["data"]]
    rows$node  <- c(rows$node, names(data))
    rows$owner <- c(rows$owner, rep(paste0("the formula for '", parameter, "' (its data)"), length(data)))
    rows$data  <- c(rows$data, rep(TRUE, length(data)))
    rows$value <- c(rows$value, unname(data))
  }

  rows
}

# The names of the user ('source', 'label' the name as the user wrote it):
# the base name of each 'prior_list' entry, each name of the model 'data'
# ('value' the entry), and the base name of each left-hand side of
# 'model_syntax' (.bt_jags_syntax_defined_names(), any relation in any block
# or loop; a syntax that cannot be read is left to JAGS, which reports it).
.bt_user_node_names <- function(model_syntax = NULL, data = NULL, prior_list = NULL){

  priors     <- as.character(names(prior_list))
  data_names <- as.character(names(data))
  syntax     <- if(!is.null(model_syntax)){
    tryCatch(.bt_jags_syntax_defined_names(model_syntax), error = function(e) character())
  }

  list(
    node   = c(trimws(.bt_jags_parameter_base(priors)), data_names, syntax),
    label  = c(priors, data_names, syntax),
    source = rep(c("prior_list", "data", "syntax"), c(length(priors), length(data_names), length(syntax))),
    value  = c(vector("list", length(priors)), lapply(seq_along(data_names), function(i) data[[i]]),
               vector("list", length(syntax)))
  )
}

# The names that a JAGS syntax defines: the base name of the left-hand side
# of each relation ('~', '<-', or '='), in the model or a data block and in
# any loop (.bt_jags_syntax_graph()).
.bt_jags_syntax_defined_names <- function(syntax){

  graph <- .bt_jags_syntax_graph(syntax)
  unique(c(graph$stochastic, names(graph$deterministic), graph$data))
}

# The names of the internal nodes that BayesTools generates for a fit are
# reserved: a name of the user ('user', .bt_user_node_names(): a 'prior_list'
# entry, a 'data' entry, or a left-hand side of the model syntax) that is an
# internal root ('generated', .bt_generated_node_roots()) stops before JAGS
# compiles the model, whatever its subscript, loop, or value. JAGS would
# otherwise redefine the node, fail to compile, end the R process, or silently
# observe a sampled node at the data. A data entry identical to the data a
# formula generates under that name is the same data. Every other definition
# is left to JAGS. 'add_parameters' entries only monitor nodes and may name
# generated ones.
.bt_check_generated_node_names <- function(generated, user){

  if(length(generated$node) == 0L || length(user$node) == 0L){
    return(invisible(TRUE))
  }
  subject <- c(
    prior_list = "The 'prior_list' entry",
    data       = "The model 'data' entry",
    syntax     = "The node of the model syntax"
  )
  remedy <- c(
    prior_list = "Rename the 'prior_list' entry.",
    data       = "Rename the 'data' entry.",
    syntax     = "Rename the node in the model syntax."
  )
  for(source in names(subject)){
    for(u in which(user$source == source)){
      rows <- which(generated$node == user$node[[u]])
      if(identical(source, "data")){
        # the same data as the formula generates
        same <- vapply(rows, function(row){
          generated$data[[row]] && identical(user$value[[u]], generated$value[[row]])
        }, logical(1))
        rows <- rows[!same]
      }
      if(length(rows) > 0L){
        name  <- user$label[[u]]
        owner <- generated$owner[[rows[[1L]]]]
        .bt_generated_node_name_stop(
          paste0(subject[[source]], " '", name, "' is named like a node that ", owner, " generates. ",
                 remedy[[source]]),
          name = name, source = source, owner = owner
        )
      }
    }
  }

  invisible(TRUE)
}

# A formula parameter is the vector of nodes that its formula defines. A
# 'prior_list' entry of exactly that name whose prior writes a node of the
# name declares the whole vector again as a scalar, which no model can hold
# and which ends the R process in JAGS instead of an error: it stops here.
# Every other definition of a formula parameter stays with JAGS (an indexed
# entry, an entry that writes no node of its name such as prior_none(), the
# model syntax, the data).
.bt_check_formula_parameter_priors <- function(parameters, prior_syntax, user_priors){

  for(name in intersect(intersect(user_priors, parameters), names(prior_syntax[["pieces"]]))){
    if(name %in% .bt_jags_syntax_defined_names(prior_syntax[["pieces"]][[name]])){
      owner <- paste0("the formula for '", name, "'")
      .bt_generated_node_name_stop(
        paste0("The 'prior_list' entry '", name, "' is named like the parameter that ", owner,
               " defines. Rename the 'prior_list' entry."),
        name = name, source = "prior_list", owner = owner
      )
    }
  }

  invisible(TRUE)
}

# The condition of a name of the user that is a node the fit generates: its
# 'name', the 'source' of the name ("prior_list", "data", "syntax", or
# "add_parameters"), and the 'owner' that generates the node; 'class' adds the
# classes of the check that caught the collision, and 'parent' the classes
# between BayesTools_node_name_clash and "error" (a check whose condition was
# a simpleError keeps that class).
.bt_generated_node_name_stop <- function(message, name, source, owner, class = NULL, parent = NULL){

  stop(structure(
    class = unique(c(class, "BayesTools_generated_node_name", "BayesTools_node_name_clash", parent, "error",
                     "condition")),
    list(message = message, call = NULL, name = name, source = source, owner = owner)
  ))
}

# The parameter name without its index: "tau[1]" is a coordinate of "tau".
.bt_jags_parameter_base <- function(x){

  sub("\\[.*$", "", x)
}

.bt_validate_jags_add_parameters <- function(add_parameters, prior_list){

  if(length(add_parameters) == 0L){
    return(invisible(TRUE))
  }
  if(any(!nzchar(add_parameters))){
    stop(
      "The 'add_parameters' argument cannot contain empty parameter names.",
      call. = FALSE
    )
  }
  if(length(prior_list) == 0L){
    return(invisible(TRUE))
  }

  prior_parameters <- unique(c(names(prior_list), JAGS_to_monitor(prior_list)))
  overlap <- add_parameters[
    .bt_jags_parameter_base(add_parameters) %in%
      .bt_jags_parameter_base(prior_parameters)
  ]
  if(length(overlap) > 0L){
    stop(
      "The 'add_parameters' argument must not include parameters already ",
      "monitored through 'prior_list': ",
      paste(unique(overlap), collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' @rdname JAGS_fit
JAGS_extend <- function(fit, autofit_control = list(max_Rhat = 1.05, min_ESS = 500, max_error = 0.01, max_SD_error = 0.05, max_time = list(time = 60, unit = "mins"), sample_extend = 1000, restarts = 10, max_extend = 10, check_indicators = FALSE, monitor = NULL),
                        parallel = FALSE, cores = NULL, silent = TRUE,
                        runtime_setup = attr(fit, "runtime_setup", exact = TRUE),
                        runtime_cache = attr(fit, "runtime_cache", exact = TRUE),
                        worker_output = NULL, adapt = NULL,
                        runtime_report = attr(fit, "runtime_report", exact = TRUE)){

  .bt_check_numeric_locale()
  if(inherits(fit, "BayesTools_draws_view")){
    stop(.bt_draws_view_condition(
      c("BayesTools_draws_view_sampling_unavailable", "BayesTools_sampling_unavailable"),
      "Sampling extension is unavailable for a derived-draw view. Extend 'fit$original_fit' with 'JAGS_extend()' and regenerate the view with 'JAGS_with_draws()'.",
      operation = "extension"
    ))
  }
  if(inherits(fit, "runjags")){
    .bt_stop_refit_required(
      "This fit was produced by runjags. Refit it with JAGS_fit() before extending its chains."
    )
  }
  if(!inherits(fit, "BayesTools_fit") || inherits(fit, "error")){
    stop("'fit' must be a fitted 'BayesTools_fit'.", call. = FALSE)
  }
  backend <- fit[["backend"]]
  fitted_jags <- if(is.list(backend)) backend[["jags"]]
  jags_major <- rjags::jags.version()[, 1L]
  if(!is.character(fitted_jags) || length(fitted_jags) != 1L || is.na(fitted_jags) ||
     !startsWith(fitted_jags, paste0(jags_major, "."))){
    .bt_stop_refit_required(
      "The fit has no compatible JAGS version record. Refit it with JAGS_fit() before extending its chains."
    )
  }
  state <- fit[["end_state"]]
  chains <- length(fit[["mcmc"]])
  if(chains == 0L || !is.list(state) || length(state) != chains ||
     !all(vapply(state, function(chain){
       is.list(chain) && is.character(chain[[".RNG.name"]]) &&
         length(chain[[".RNG.name"]]) == 1L && !is.na(chain[[".RNG.name"]]) &&
         nzchar(chain[[".RNG.name"]]) && is.numeric(chain[[".RNG.state"]]) &&
         length(chain[[".RNG.state"]]) > 0L
     }, logical(1)))){
    .bt_stop_refit_required(
      "The fit does not contain the final state of every chain. Refit it with JAGS_fit() before extending."
    )
  }

  check_bool(parallel, "parallel", allow_NA = FALSE)
  check_int(cores, "cores", lower = 1, allow_NULL = TRUE, allow_NA = FALSE)
  if(!is.null(cores)){
    cores <- .JAGS_whole_count(cores)
  }
  check_bool(silent, "silent", allow_NA = FALSE)
  # Only NULL inherits; any other value is validated as for JAGS_fit() and,
  # as there, run as the whole number the validator accepted.
  if(!is.null(adapt)){
    .JAGS_check_adapt(adapt)
    adapt <- .JAGS_whole_count(adapt)
  }
  worker_output <- .JAGS_validate_worker_output(worker_output)
  .JAGS_validate_runtime_setup(runtime_setup)
  .JAGS_validate_runtime_cache(runtime_cache)
  .JAGS_validate_runtime_report(runtime_report)
  runtime_state <- attr(fit, "runtime_state", exact = TRUE)
  last_valid_runtime_state <- runtime_state
  # Only the local input copy loses these attributes. Retained snapshots must
  # never travel inside the fit to every extension worker. The input's
  # runtime report describes earlier runs, not those of this call.
  attr(fit, "runtime_state") <- NULL
  attr(fit, "runtime_cache") <- NULL
  attr(fit, "runtime_report_values") <- NULL
  attr(fit, "runtime_report") <- NULL
  # The backend would continue a compiled model still alive in this session,
  # so that an extension depended on earlier in-memory extensions of the same
  # object. Extending from the stored chain states alone makes it depend only
  # on the fitted object, as after saving and reloading it.
  fit[["live_model"]] <- NULL
  fitted_parameter_map <- parameter_map(fit)
  backend_anchor     <- attr(fit, "backend_anchor", exact = TRUE)
  sampler_declarations <- attr(fit, "sampler_declarations", exact = TRUE)
  formula_design     <- attr(fit, "formula_design", exact = TRUE)
  # the sampler policy is the fit's: its compiled model already holds the
  # choices it records, and the extension keeps the record (checked against
  # the fitted designs, never executed)
  sampler_policy     <- .bt_sampler_policy_fit_record(fit, .bt_JAGS_bridge_formula_design_list(formula_design))

  coordinates <- .bt_require_fit_contract(fit)
  .bt_R2_validate_fitted_owners(fit)
  if(!is.null(formula_design)){
    if(!is.list(formula_design) || is.null(names(formula_design)) ||
       any(!nzchar(names(formula_design))) || anyDuplicated(names(formula_design))){
      .bt_stop_refit_required(
        "JAGS_extend() cannot preserve malformed formula-design metadata. Refit the model with this version of BayesTools."
      )
    }
    JAGS_formula_name_map(fit)
    for(parameter in names(formula_design)){
      .bt_regularized_check_fitted_priors(formula_design[[parameter]], attr(fit, "prior_list", exact = TRUE))
      .bt_validate_formula_design_replay_schema(
        formula_design[[parameter]],
        context = paste0("JAGS_extend() formula '", parameter, "'")
      )
      .bt_formula_scale_finalized_check(formula_design[[parameter]]$formula_scale,
        parameter, require_owner = TRUE)
      if(!identical(attr(formula_design[[parameter]]$formula_scale, "unscale_design", exact = TRUE),
                    attr(attr(fit, "formula_scale", exact = TRUE)[[parameter]], "unscale_design", exact = TRUE))){
        .bt_stop_refit_required("JAGS_extend() formula declaration carriers disagree. Refit the model with this version of BayesTools.")
      }
    }
  }
  JAGS_draw_geometry(fit)

  # extract fitting information
  prior_list        <- attr(fit, "prior_list")
  model_syntax      <- attr(fit, "model_syntax")
  required_packages <- attr(fit, "required_packages")
  jags_modules      <- attr(fit, "jags_modules")
  add_parameters    <- attr(fit, "add_parameters")
  formula_scale     <- attr(fit, "formula_scale")
  prior_list        <- .complete_factor_metadata_prior_list(prior_list)
  if(is.null(add_parameters)){
    add_parameters <- character()
  }
  .bt_validate_jags_add_parameters(add_parameters, prior_list)
  autofit_control <- JAGS_check_and_list_autofit_settings(autofit_control)
  # The stored convergence roles give the selection of the public check.
  .bt_convergence_validate_monitor(
    fit = fit,
    coordinates = coordinates,
    monitor = autofit_control[["monitor"]]
  )
  # An explicit 'adapt' applies to this call; the record keeps the initial one.
  adaptation <- .bt_fit_adaptation_record(fit)
  if(is.null(adapt)){
    adapt <- adaptation$initial
  }
  # 'adapt' counts draws at the fit's thinning: a rebuilt sampler adapts for
  # 'adapt * thin' iterations, which rjags counts as an integer (an object
  # without 'thin' cannot be run and is left to the backend)
  adapt_iterations <- as.double(adapt) * fit[["thin"]]
  if(length(adapt_iterations) == 1L && adapt_iterations > .Machine$integer.max){
    stop("The 'adapt' setting of ", format(adapt, scientific = FALSE), " draws at the fit's 'thin' of ",
      format(fit[["thin"]], scientific = FALSE), " would run ",
      format(adapt_iterations, scientific = FALSE), " adaptation iterations, beyond the largest iteration count (",
      .Machine$integer.max, "). Reduce 'adapt'.", call. = FALSE)
  }

  cl <- NULL
  runtime_started <- FALSE
  if(parallel){
    if(is.null(cores)){
      cores <- chains
    }
    cl <- .JAGS_runtime_cluster_start(
      cores = min(cores, chains), chains = chains,
      packages = unique(c(required_packages, "BayesTools")), runtime_setup = runtime_setup,
      jags_modules = jags_modules, warn = !silent,
      worker_output = worker_output
    )
    on.exit(.JAGS_runtime_cluster_stop(cl), add = TRUE)
    .JAGS_run_runtime_cache(runtime_cache, "restore", chains, cl, runtime_state)
    runtime_state <- NULL
  }else{
    on.exit(.JAGS_finish_runtime_setup(
      if(runtime_started) runtime_setup else NULL, chains), add = TRUE)
    .JAGS_require_packages(required_packages)
    .JAGS_load_modules(jags_modules, warn = !silent)
    runtime_started <- TRUE
    .JAGS_run_runtime_setup(runtime_setup, chains)
    .JAGS_run_runtime_cache(runtime_cache, "restore", chains, state = runtime_state)
    runtime_state <- NULL
  }

  start_time <- .bt_autofit_clock()
  supplied_draws <- NROW(fit[["mcmc"]][[1L]])
  iteration  <- 0
  converged  <- FALSE
  last_valid_fit <- fit
  extension_failed <- FALSE
  last_valid_capture_warnings <- character()
  captured_after_success <- FALSE
  reports <- .bt_runtime_reports_empty()
  # After each extension, fitting stops once every diagnostic that can be
  # assessed meets the criteria, also when others are not assessable, and then
  # warns about those (.bt_autofit_check()).
  # sample_extend = "auto" sizes each extension when the loop is about to run
  # it, from the diagnostics of the last failed check (assessing every
  # selected quantity); the first one from a check of the supplied fit
  auto_extend <- identical(autofit_control[["sample_extend"]], "auto")
  extend_converged <- function(fit, max_Rhat = autofit_control[["max_Rhat"]]){
    .bt_autofit_check(fit, coordinates, prior_list, autofit_control, max_Rhat = max_Rhat)
  }
  failed_check <- NULL

  while(!converged){

    elapsed <- .bt_autofit_elapsed(start_time, autofit_control[["max_time"]])
    stop_constraint <- if(!is.null(elapsed) && elapsed[["time"]] > autofit_control[["max_time"]][["time"]]){
      "max_time"
    }else if(!is.null(autofit_control[["max_extend"]]) && iteration >= autofit_control[["max_extend"]]){
      "max_extend"
    }
    if(is.null(stop_constraint) && auto_extend){
      # at most what the time left allows at the rate of the draws of this
      # call; its first extension has no rate yet and is not capped
      time_cap <- .bt_autofit_time_cap(autofit_control[["max_time"]], elapsed[["secs"]],
        draws = NROW(fit[["mcmc"]][[1L]]) - supplied_draws)
      if(time_cap < 100){
        stop_constraint <- "max_time"
      }
    }
    if(!is.null(stop_constraint)){
      warning_message <- paste0("The automatic model fitting was terminated due to the '", stop_constraint, "' constraint.")
      fit <- .bt_append_fit_warnings(fit, warning_message)
      if(!silent){
        warning(warning_message, immediate. = TRUE)
      }
      break
    }

    sample_extend <- if(auto_extend){
      if(is.null(failed_check)){
        # With one chain, the check skips R-hat with a warning that the check
        # after this extension gives; this one only sizes the extension.
        failed_check <- extend_converged(fit,
          max_Rhat = if(chains > 1L) autofit_control[["max_Rhat"]])
      }
      min(.bt_autofit_extension_size_from(failed_check, fit, autofit_control), time_cap,
        .bt_autofit_iteration_cap(fit[["thin"]]))
    }else{
      autofit_control[["sample_extend"]]
    }
    if(!.bt_extension_fits_iterations(fit, sample_extend, adapt)){
      warning_message <- .bt_iteration_limit_message(sample_extend)
      fit <- .bt_append_fit_warnings(fit, warning_message)
      if(!silent){
        warning(warning_message, immediate. = TRUE)
      }
      break
    }
    run <- .bt_run_extension(fit, sample = sample_extend,
      adapt = adapt, cl = cl, silent = silent)
    extension <- run$extension
    reports <- .bt_runtime_report_after_run(reports, runtime_report, extension,
      chains, if(parallel) cl else NULL)

    if(inherits(extension, "error")){
      warning_message <- paste0(
        "The model extension failed; returning the last valid fit. ",
        "Backend error: ",
        conditionMessage(extension)
      )
      fit <- .bt_append_fit_warnings(last_valid_fit, warning_message)
      extension_failed <- TRUE
      warning(
        warning_message,
        call. = FALSE,
        immediate. = TRUE
      )
      break
    }

    # The backend returns a new object; carry the fit's warning history.
    fit <- .bt_append_fit_warnings(
      extension,
      c(attr(last_valid_fit, "warnings", exact = TRUE), run$warnings)
    )
    adaptation <- .bt_adaptation_add_extension(adaptation, adapt, run$rebuilt)
    attr(fit, "adaptation") <- adaptation
    last_valid_fit <- fit
    captured <- .JAGS_capture_runtime_cache(
      runtime_cache, chains, if(parallel) cl else NULL)
    last_valid_runtime_state <- captured$state
    last_valid_capture_warnings <- captured$warnings
    captured_after_success <- TRUE
    converged <- extend_converged(fit)

    if(!converged){
      iteration <- iteration + 1
      failed_check <- converged
    }
  }
  .bt_autofit_warn_not_assessable(converged, silent)

  # add information to the fitted object
  fit[["live_model"]] <- NULL
  attr(fit, "prior_list")   <- prior_list
  attr(fit, "model_syntax") <- model_syntax
  attr(fit, "add_parameters") <- add_parameters
  attr(fit, "required_packages") <- required_packages
  attr(fit, "jags_modules") <- jags_modules
  attr(fit, "runtime_setup") <- runtime_setup
  attr(fit, "backend_anchor") <- backend_anchor
  if(!is.null(fit$samplers) && NROW(sampler_declarations$gates) > 0L){
    sampler_declarations$gate_claims <- .bt_sampler_fit_gate_claims(
      sampler_declarations$gates, prior_list, fit)
  }
  if(!is.null(sampler_declarations$r2_orbit)){
    sampler_declarations$r2_orbit <- .bt_r2_orbit_record_extend(
      sampler_declarations$r2_orbit, attr(fit, "r2_orbit_report", exact = TRUE))
  }
  attr(fit, "r2_orbit_report") <- NULL
  attr(fit, "sampler_declarations") <- sampler_declarations
  attr(fit, "sampler_policy") <- sampler_policy
  if(!is.null(formula_scale)){
    attr(fit, "formula_scale") <- formula_scale
  }
  if(!is.null(formula_design)){
    attr(fit, "formula_design") <- formula_design
  }

  attr(fit, "parameter_map") <- fitted_parameter_map
  fit <- .bt_attach_draw_geometry(fit)
  fit <- .bt_attach_fit_contract(fit)

  attr(fit, "runtime_cache") <- runtime_cache
  attr(fit, "runtime_report") <- runtime_report
  if(isTRUE(extension_failed) || isTRUE(captured_after_success)){
    attr(fit, "runtime_state") <- last_valid_runtime_state
    fit <- .bt_append_fit_warnings(fit, last_valid_capture_warnings)
  }else{
    captured <- .JAGS_capture_runtime_cache(
      runtime_cache, chains, if(parallel) cl else NULL)
    attr(fit, "runtime_state") <- captured$state
    fit <- .bt_append_fit_warnings(fit, captured$warnings)
  }
  attr(fit, "runtime_report_values") <- .JAGS_runtime_report_value(reports$runs)
  fit <- .bt_append_fit_warnings(fit, reports$warnings)
  return(fit)
}

# The clock of the 'max_time' limit of automatic fitting.
.bt_autofit_clock <- function(){
  Sys.time()
}

# The time on that clock since 'start_time', from one reading: 'time' in the
# unit of 'max_time', which its limit is compared with, and 'secs' in
# seconds, which the time cap of automatic extensions uses; NULL without a
# limit, and the clock is then not read.
.bt_autofit_elapsed <- function(start_time, max_time){

  if(is.null(max_time)){
    return(NULL)
  }
  now <- .bt_autofit_clock()
  c(
    time = as.numeric(difftime(now, start_time, units = max_time[["unit"]])),
    secs = as.numeric(difftime(now, start_time, units = "secs"))
  )
}
