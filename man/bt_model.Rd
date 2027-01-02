\name{bt_model}
\alias{bt_model}
\alias{bt_regression}
\alias{bt_fit}
\alias{bt_sampler_counts}
\alias{bt_sampler_program}
\alias{bt_model_add_monitors}
\alias{bt_sampler_scale}
\alias{bt_refit}
\alias{bt_drop_module_cache}
\alias{bt_formula_at}
\alias{bt_contributions}
\alias{bt_basis_inputs}
\alias{bt_component_scales}
\alias{bt_record}
\title{Compile and fit a model with explicit inclusion groups}
\description{A declaration gives each parameter a prior, JAGS binding and group. A group with a null law shares a single indicator across all its coordinates. Fit a new source or extend one from its stored terminal states. A regression uses the same fitted design for sampling and prediction.}
\usage{
bt_model(syntax, data, priors, nodes = names(priors), groups = names(priors), nulls = list(),
    derived = character())

bt_regression(design, likelihood, data, priors, nulls = list(), derived = character(),
    scale = NULL, auxiliary = list(), component_scales = NULL, auxiliary_charts = NULL,
    aliases = NULL, expanded = FALSE, gaussian = NULL,
    gate_prior = NULL, improper = NULL, budget = NULL)

bt_fit(model, ..., samplers = NULL)

bt_sampler_counts(clear = FALSE)

bt_sampler_scale(law)

bt_sampler_program(model, groups, sites, gaussian = NULL, orbit = NULL, reduced = NULL,
  namespace = NULL, modules = NULL, inactive_likelihood_invariant = FALSE,
  branches = 0L, grid = c(0, 0, 0), rules = 3L, min_acceptance = 0,
  effects = NULL, jumps = NULL, average = NULL, joint_gates = NULL)

bt_model_add_monitors(model, monitors)

bt_drop_module_cache(fit)

bt_refit(fit, sample, adapt = 0L, cores = 1L, discard_previous = FALSE, silent = NULL,
    module_control = NULL)

bt_formula_at(fit, newdata = NULL, coefficients = NULL)

bt_contributions(model, draws)

bt_basis_inputs(model, draws)

bt_component_scales(model, draws, newdata = NULL)

bt_record(type, fields)
}
\arguments{
\item{silent}{Suppress compilation messages. A null value retains the previous setting.}
\item{module_control}{Optional list with functions \code{begin(previous, config)} and \code{end(config)} and a configuration named \code{config}. The first function installs acceleration data before model compilation. The second may return serializable cache data for the next run. Supply the hooks again when extending. They must leave the target distribution unchanged.}
\item{samplers}{Optional named list. Use \code{gates = TRUE} to refresh inactive priors and \code{blocks = TRUE} for directional slice sampling of grouped normal coefficients. A character vector \code{probabilities} requests exact Bernoulli transition probabilities by group. Supply \code{orbit} from \code{\link{bt_r2_orbit}} for a declared variance budget, or \code{gaussian} from \code{\link{bt_gaussian_sampler}} for a reduced Gaussian or binomial likelihood. Orders and groups are fixed at compilation.}
\item{law}{Scalar prior law. The proposal scale is its interquartile range divided by that of a standard normal, or \code{NULL} for a fixed or indirect binding.}
\item{sites}{Domain compiler records for the stochastic nodes claimed by each sampler group. Prefer the \code{samplers} argument of \code{bt_fit()} for ordinary use.}
\item{orbit, reduced}{Optional R-squared budget or joint sampler declaration.}
\item{effects}{Optional declaration of random effects with sampled standard normal innovations. Fixed effects, their inclusion, standard deviations and correlations then also move jointly with these effects. A list with \code{blocks} and optionally \code{scale}. Each block has a character matrix \code{innovations} (groups by coefficients), the numeric matrix \code{design} (observations by coefficients), the integer \code{group} of each observation and the node \code{loading} with the scale of the block. Optional elements are the node \code{factor} with the lower triangle by row of the covariance factor of the coefficients, \code{covariance} with the identifiers of the parameters that enter this factor only, \code{group_factor} with known factors of the groups (a vector, or a lower triangular matrix for correlated groups), \code{leaf}, and \code{gate} with the identifier of the inclusion indicator of the block. The list \code{scale} has the identifier \code{root} of the total standard deviation, the identifiers \code{shares} of its variance shares, and the matrix \code{paths} (variances by shares) with 1 for a share, -1 for the remainder and 0 otherwise. The \code{leaf} of a block is its row in \code{paths}. An optional character vector \code{hold} names inclusion indicators that these moves must not switch. The optional \code{gates} of \code{scale} are the inclusion indicators of the variances. Each element of the optional list \code{pairs} has the numbers of two blocks with one effect each in the same rows, which then trade their variance and inclusion. The optional list \code{working} describes a normal model of independent observations with their values \code{y}, the node \code{mean} with all means and the node \code{precision} with all precisions. Moves that change the likelihood take their proposals from it. A variance without a block then belongs to an effect that is integrated out of the likelihood. It may be an approximation, but both nodes must depend on parameters of the model. The first iterations of each chain verify that the declaration matches the model.}
\item{joint_gates}{Optional domain declaration of a location block, sampled
random intercepts and the selection labels, weights, precision and loadings.
The block has at most five centred normal slabs with independent, equally
likely indicators and zero null values. Its proposal shifts standard normal
innovations while changing indicators and coefficients. The supplied
predictor must use the declared design, group membership and loadings,
with any remaining offset, loadings, precision and selection inputs invariant
during the move. The acceptance probability uses the model likelihood.}
\item{jumps}{Optional names of the \code{sites} of a mixture of models including its inclusion indicators, branch label and the parameters that they control. When the graph and fitted approximations allow a jump, the sampler also proposes a state of all indicators and the label together with new values of all these parameters. The proposals come from normal approximations of the posterior of every state, which each session prepares from starting values that do not depend on the chains. Parameters that are out of the model must not affect the likelihood. Mixtures with more than 10,000 states, or with more than 100 states of the label and of indicators that control other parameters than unbounded scalars, are fitted without jumps. Jumps are
also skipped if a one-sided prior depends on an indicator or the label, another
prior on any other sampled parameter, or the likelihood on an undeclared sampled
quantity. Otherwise fitting stops if the levels of an indicator, the bounds of a
prior or the location of an unbounded normal, t, logistic or Laplace prior depend
on an indicator or the label. An indicator with such levels counts as one state.
States without a usable approximation take no part in the jumps, so the other
samplers must be able to reach them.
Vectors need a declared sampler.

For scalar cluster effects, supply a list with these names in \code{nodes}
and a separate list \code{cluster}. Its \code{innovations} are the names
of independent standard normal sites, one per group. The integer vector
\code{group} indexes them by observation. Supply the responses \code{y},
positive standard errors \code{se}, and names of the graph nodes for the
common scalar \code{loading}, observation \code{mean} and \code{precision}
vectors and the \code{branch} switch. The working mean adds the loading
times the innovation to its value at zero innovations.
For selection, \code{sign} is 1 or -1 for the direction of the effect,
\code{cuts} are decreasing thresholds for signed responses in units of
the standard error, and \code{weights} names one vector of interval
weights per branch in \code{labels}, from highest to lowest interval.
For Gaussian observations set \code{sign = 1} and omit the cuts, labels
and weights. For a Gaussian branch, the sampler uses the normal conditional of the
innovations given the proposed values. For selection with a nonzero loading,
it draws the whole vector from a mixture of independent normals (90 percent)
and independent Student distributions with eight degrees of freedom
(10 percent). Acceptance uses the full likelihood and the proposal densities
in both directions.
With cluster effects it fits every state separately and skips jumps above
100 combinations of the branch and all indicators. Fitting stops if the prior of
one of them has another as a parent.}
\item{average}{Optional Gaussian part of a nine-branch mixture with sampled
group effects. This declaration is for a domain compiler. The unadjusted
branch is first. The last two add a positive slope with a half-Cauchy
prior. Indicators must be independent and equally likely to be on or off.
The matrix \code{design} contains the outcome, fixed-effect columns, two
slope columns and the group-effect columns, all in the same coordinates.
The integer vectors \code{gates}, \code{group} and \code{second} index the
indicator of each coefficient and the group and any parent of each row.
Use \code{type} equal to \code{"fixed"} for two or three equal-variance
coefficients with correlation 0.5, \code{"correlation"} for two with a
uniform variance share and correlation, or \code{"nested"} for two nested
pairs with fixed correlation 0.5 and a uniform variance share. Whiten
the columns by the sampling covariance within groups. For one group
intercept use \code{"cluster"}, \code{"split"} for separately switched
components or \code{"diagonal"} when the residual component also has
variance multipliers in the columns of \code{diagonal} with stick fractions
at \code{sticks}. These take sampling variances in \code{variance}.
List the scalar \code{nodes} in order of label, slopes, fixed effects,
indicators, total SD, first variance indicator, optional variance share,
optional correlation or second indicator, and innovations by group.
For split intercept models \code{component} gives the graph references
\code{mean}, \code{precision} and \code{weights} for the six other branches,
and \code{observed} with outcomes, standard errors, five cuts and direction.
The declaration must cover all terms that depend on the updated sites.}
\item{namespace, modules, inactive_likelihood_invariant, branches}{Optional sampler namespace prefix (at most 32 ASCII bytes), required JAGS modules, whether inactive parameter redraws leave the likelihood invariant, and how many branch labels are declared.}
\item{monitors}{Distinct valid JAGS node names to append to the model monitor list.}
\item{grid, rules, min_acceptance}{Three proposal grid steps, the surrogate rule limit and the minimum per-direction adaptation acceptance.}
\item{clear}{Reset the process counters for proposal corrections. The count pair gives proposed and accepted transitions.}
\item{discard_previous}{If true, treat all earlier draws as warm-up. Continue from their terminal states and keep only the new draws.}
\item{cores}{Number of threads that run the chains. It does not change the draws, except for rounding. Chains with samplers of the \code{glm} module of JAGS run one after another.}
\item{component_scales}{Alternative to a common \code{scale}. Named list
of descriptions for separate standard deviation predictors. Each description
supplies \code{id} for the nonnegative baseline prior coordinate,
\code{node} for the JAGS vector used in the likelihood, \code{design} for
the fitted log-linear predictor including an intercept, \code{ids} for
its slope coordinates, and a distinct group \code{prefix}. Supply
\code{groups} as the prefixed design terms for those slopes in column
order, or \code{character()} for a constant scale.}
\item{scale}{Optional aligned design for a natural SD times an exponential predictor.}
\item{aliases}{Optional named character vector mapping additional scalar nodes to ungated regression coefficients. Each alias shares its source's law, sampled value and bridge coordinate.}
\item{expanded}{Logical; if \code{TRUE}, \code{priors} and \code{nulls} are already keyed by resolved coefficient and parameter IDs rather than formula term names.}
\item{gaussian}{Optional binding of a \code{\link{bt_gaussian}()} likelihood of the same design. It replaces the predictor and the observation statements; \code{likelihood} then holds only the definitions it uses, or \code{character()}.}
\item{budget}{Optional \code{\link{bt_total_budget}()} that divides a total SD between the terms of the design and an auxiliary residual SD.}
\item{gate_prior}{Optional joint prior of gates of this model from \code{\link{bt_gate_prior}()}, or a list of independent ones for different gates. By default all gates are independent.}
\item{improper}{Optional character vector of JAGS distributions, named by parameters with an improper prior from \code{\link{prior_jeffreys}()} that cannot be excluded. Each replaces the distribution of its parameter in the program. Its density must be that of the declared prior times a factor, which can depend on data and on other parameters. \code{\link{bt_bridge}()} then needs a \code{log_likelihood} that includes the factor. With a \code{scale} design, the prior of \code{tau} can use the relative standard deviations \code{relative[i]}.}
\item{auxiliary_charts}{Optional named list for sampling a standard
normal auxiliary in centered coordinates. Each entry gives the scalar
JAGS names \code{node} for the sampled value, \code{mean} for its center
(or \code{"0"}), and \code{sd} for a strictly positive scale. The mean
and scale may depend on model parameters but must be independent of
the auxiliary innovation. The stored auxiliary remains the standardized
innovation, so evidence calculations integrate its standard normal law.}
\item{auxiliary}{Named scalar laws for latent coordinates, in compiler order.}
\item{syntax}{A JAGS model block without declarations for the priors supplied here.}
\item{data}{Named list of numeric arrays. In a regression the predictor supplies X and N.}
\item{priors}{Named list of prior laws, one per coordinate. In a regression the name can also be a term of the design. The law of a term must fit its contrasts, as in \code{\link{bt_expand_priors}()}. A \code{prior()} under the ID of a coefficient, such as \code{mu_b} or \code{mu_f[1]}, is not checked. A contrast stated by \code{prior_factor()} has to agree with the design there too.}
\item{nodes}{Distinct scalar JAGS names in prior order.}
\item{groups}{One inclusion group per coordinate. For \code{bt_sampler_program}, a list of sampler declarations. A domain package can request \code{exchange = TRUE} in a group with \code{coarse = TRUE} if its proposal hook supports an exchange correction. The hook corrects the surrogate with auxiliary samples or the exact likelihood ratio.}
\item{nulls}{Named list of null laws. A gate applies to every coordinate in its group.}
\item{derived}{Additional scalar monitors named by their public coordinate IDs.}
\item{design}{Training design from \code{bt_design()}.}
\item{likelihood}{JAGS statements using the linear predictor eta and the number of rows N.}
\item{model}{A compiled declaration.}
\item{...}{Sampling settings passed to \code{bt_run()}.}
\item{fit}{A current fitted source.}
\item{sample}{Number of additional retained draws per chain.}
\item{adapt}{Adaptation draws when rebuilding the sampler.}
\item{newdata}{Optional data frame of new settings.}
\item{coefficients}{Optional numeric matrix with one column for each design ID
and any scalar multiplier sources.}
\item{draws}{A numeric matrix of raw coefficient draws and named multiplier
sources. Additional columns are ignored.}
\item{type}{Record class name.}
\item{fields}{Named fields for a locked record.}
}
\details{
A location slope can carry a \code{multiply_by} attribute, containing a
finite scalar or a scalar prior coordinate outside both regression designs.
\code{bt_contributions()} applies it once on the fitted scale. A slope
coefficient remains in its own units in \code{bt_basis_inputs()}. Its
centering shift enters lower-order coefficients on the contribution scale.
A lower-order term with a different nontrivial multiplier requires a
separate interpretation. In this case request standardized coefficients.
}
\value{\code{bt_component_scales()} returns one matrix per component,
with a row per posterior draw and a column per predictor setting.
The two coefficient helpers return matrices with one row per draw.
The model and fit are locked records. Prediction returns one row per draw and one column per setting. The record constructor is for package developers.}
\examples{
d <- bt_design(~x, data.frame(x = c(1,2,3)))
p <- prior("normal", list(0,1))
m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
                   list(y = c(0,1,1)), list(mu_intercept=p, mu_x=p))
fit <- bt_fit(m, chains=2L, sample=250L, adapt=500L, burnin=100L, seed=21L)
colMeans(bt_formula_at(fit))
}
