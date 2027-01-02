# Grouping, term coding and covariance parameters are separate declarations.
# A constructor describes intent. bt_covariance() resolves names on a design.
.random_record <- function(type, ...) {
  fields <- list(...)
  if (anyDuplicated(names(fields)) || any(!nzchar(names(fields)))) .model_stop("Name each block once.")
  structure(fields, class = type)
}
.switches <- function(...) {
  if (!all(vapply(list(...), function(x) isTRUE(x) || isFALSE(x), logical(1)))) {
    .model_stop("Use scalar logical monitoring flags.")
  }
}
# See bt_covariance() for the model and derivation.
#' @rdname prior_random
#' @order 6
prior_lkj <- function(eta = 1, include_correlation = TRUE, include_primitives = FALSE) {
  .switches(include_correlation, include_primitives)
  if (!is.numeric(eta) || length(eta)!=1L || !is.finite(eta) || eta <= 0) .model_stop("Use positive LKJ shape.")
  .random_record("bt_lkj", eta = eta, include_correlation = include_correlation,
                 include_primitives = include_primitives)
}
.proper_sd <- function(sd) {
  laws <- if (inherits(sd, c("bt_law", "bt_mixture"))) list(sd) else sd
  for (law in laws[vapply(laws, is.list, NA)]) .require_proper(law, "the prior of a random-effect SD")
}
#' @rdname prior_random
#' @order 7
random_monitor <- function(latent = TRUE, coefficients = FALSE, correlation = TRUE, lkj_primitives = FALSE) {
  .switches(latent, coefficients, correlation, lkj_primitives)
  .random_record("bt_monitor", latent = latent, coefficients = coefficients,
                 correlation = correlation, lkj_primitives = lkj_primitives)
}
#' Declare an external random-effect standard deviation
#'
#' Use an existing model quantity as the standard deviation of a random
#' block or as the total SD of a variance allocation.
#'
#' @param source One nonempty character identifier for the source.
#' @param shape Use `"scalar"` for one shared SD or `"row"` for one SD per row.
#' @param positive Does the model guarantee a strictly positive SD in
#'   every applicable row? The default allows zero.
#'
#' @returns A `bt_sd_source` list containing `source`, `shape` and `positive`.
#'   The fitting package resolves the identifier and its values.
#' @seealso [random_block()], [random_variance_allocation()]
#' @examples
#' random_sd_source("tau")
#' random_sd_source("sigma", shape = "row", positive = TRUE)
random_sd_source <- function(source, shape = c("scalar","row"), positive = FALSE) {
  .switches(positive)
  if (!.valid_ids(source) || length(source)!=1L) .model_stop("Supply a scalar SD source ID.")
  .random_record("bt_sd_source", source = source, shape = match.arg(shape), positive = positive)
}
#' @rdname prior_random
#' @order 5
random_covariance <- function(structure = NULL, sd = NULL, cor = NULL, eta = NULL,
                              cor_scale = c("fisher_z","cor","logit")) {
  if (!is.null(cor) && !is.null(eta)) .model_stop("Specify one correlation law.")
  if (!is.null(eta)) cor <- prior_lkj(eta)
  .proper_sd(sd)
  .random_record("bt_random_covariance", structure = structure, sd = sd, cor = cor,
                 cor_scale = if (missing(cor_scale)) NULL else match.arg(cor_scale))
}
#' @rdname prior_random
#' @order 2
random_block <- function(sd = NULL, covariance = NULL, cor = NULL, monitor = NULL,
                         terms = NULL, contrasts = NULL, sd_source = NULL, parameterization = NULL) {
  if (!is.null(sd_source) && (!is.null(sd) || !is.null(covariance$sd))) .model_stop("Duplicate SD source.")
  if (!is.null(covariance) && !inherits(covariance,"bt_random_covariance")) .model_stop("Expected random_covariance().")
  if (!is.null(cor) && !is.null(covariance$cor)) .model_stop("Duplicate correlation prior.")
  .proper_sd(sd)
  .proper_sd(terms)
  .random_record("bt_random_block", sd=sd, covariance=covariance, cor=cor, monitor=monitor,
                 terms=terms, contrasts=contrasts, sd_source=sd_source,
                 parameterization=parameterization)
}
#' @rdname prior_random
#' @order 4
allocation_ref <- function(allocation_name, component) {
  if (!.valid_ids(allocation_name) || length(allocation_name)!=1L ||
      !.valid_ids(component) || length(component)!=1L) .model_stop("Use named allocation and component IDs.")
  .random_record("bt_allocation_ref", name=allocation_name, component=component)
}
# See bt_variance_allocation() for the model and derivation.
#' @rdname prior_random
#' @order 3
random_variance_allocation <- function(name, terms = NULL, sd = NULL, weights = NULL, parent = NULL,
                                      target = c("block","sd_component"),
                                      scale = c("total_variance","mean_variance"), sd_source = NULL,
                                      inclusion = NULL, gate_action = c("remove","redistribute"),
                                      display_name = name, component_names = NULL) {
  if (length(name)!=1L || !.valid_ids(name)) .model_stop("Use a named variance allocation.")
  if (sum(!vapply(list(sd,sd_source,parent), is.null, logical(1))) > 1L) .model_stop("Conflicting variance sources.")
  if (!is.null(parent) && !inherits(parent,"bt_allocation_ref")) .model_stop("Supply an allocation reference.")
  .proper_sd(sd)
  .random_record("bt_allocation", name=name, terms=terms, sd=sd, weights=weights, parent=parent,
    target=match.arg(target), scale=match.arg(scale), sd_source=sd_source, inclusion=inclusion,
    gate_action=match.arg(gate_action), display_name=display_name, component_names=component_names)
}
#' Declare random effects and variance allocations
#'
#' Use `prior_random()` for shared priors and monitoring choices, and
#' `random_block()` for named overrides. These declarations describe a
#' model before it is bound to a design. The fitting package determines
#' which choices it can resolve.
#'
#' @param ... Named `random_block()` specifications and optional top-level
#'   `random_variance_allocation()` specifications.
#' @param sd Proper prior for a random-effect standard deviation. In a block
#'   this supplies the default for terms without their own SD prior. In an
#'   allocation it supplies the SD whose variance is to be divided.
#' @param covariance A `random_covariance()` specification. The shared and block
#'   specifications are stored separately. Supply the intended correlation
#'   scale with a local specification. The fitting package resolves defaults.
#' @param cor Correlation prior. Use `prior_lkj()` for an unrestricted
#'   correlation matrix and a scalar prior for a single correlation.
#'   Supply the block's correlation prior only once.
#' @param monitor Monitoring requests from `random_monitor()`.
#' @param parameterization Requested representation of the latent effects.
#'   `NULL` leaves the choice to the enclosing declaration or model.
#' @param allocation A variance allocation or list of allocations. Supply
#'   these here or in `...`.
#' @param terms For a block, a named list of term-specific SD priors.
#'   For an allocation, a character vector of block identifiers. Optional
#'   names label the children. By default the allocation uses all blocks.
#' @param contrasts Named factor coding choices for this block.
#' @param sd_source External SD from [random_sd_source()]. Omit the local
#'   `sd` and `covariance$sd` when supplying a block source.
#' @param name Unique allocation identifier.
#' @param display_name Public label used for the allocation's gates.
#' @param component_names Optional distinct public labels in child order.
#' @param parent An `allocation_ref()` identifying a share of another split.
#'   Supply at most one of `sd`, `sd_source` and `parent`.
#' @param allocation_name,component Parent allocation identifier and the
#'   label of the child whose variance is to be split again.
#' @param target Use `"block"` to divide variance among blocks, each with
#'   one distinct SD, or `"sd_component"` for the distinct SDs of a single
#'   block. The latter requires at least two SDs, no local gates
#'   and `gate_action = "remove"`.
#' @param scale With `"total_variance"` the shares divide the incoming
#'   variance. With `"mean_variance"` multiply that variance by the number
#'   of children before splitting it. Both scales apply to both targets.
#' @param weights A Dirichlet prior, positive concentrations (one or one
#'   per child), or `NULL` for concentrations of one. Named concentrations
#'   match child labels.
#' @param inclusion Optional list of probabilities or probability priors
#'   named by child. Each gated child's mean inclusion probability must
#'   be strictly between zero and one.
#' @param gate_action Use `"remove"` to drop the share of a closed gate
#'   or `"redistribute"` to divide it among open children in proportion to
#'   their shares. If all gates close, all contributions are zero.
#' @param structure Covariance structure label for the random formula.
#'   See [bt_covariance()] for the structures available on a design.
#' @param eta Positive LKJ shape. In `random_covariance()`, supplying `eta`
#'   sets `cor` to `prior_lkj(eta)`. Omit `cor` in this case.
#' @param cor_scale Scale of a supplied scalar prior. Use `"fisher_z"`
#'   for Fisher's z, `"cor"` for the correlation or `"logit"` for a logit
#'   mapping onto the admissible interval. Omitting the argument stores
#'   `NULL` for the fitting package to resolve.
#' @param include_correlation,include_primitives Request monitoring of the
#'   LKJ correlation matrix or its primitive beta coordinates.
#' @param latent,coefficients Request standardized latent effects or realized
#'   group coefficients.
#' @param correlation,lkj_primitives Request correlation matrices or
#'   primitive LKJ coordinates.
#'
#' @details
#' These constructors store requests for the fitting package. For example,
#' a block can store both an SD prior and a covariance declaration with
#' its own SD prior. Specify the SD in just one place to avoid ambiguity.
#'
#' For an unrestricted correlation matrix, `eta = 1` gives a uniform
#' distribution over correlation matrices. Larger values favor correlations
#' closer to zero. See [bt_covariance()] for the raw correlation ranges
#' and default laws once the design is known.
#'
#' Under total variance, a child with fraction `w` of an incoming SD
#' `s` receives SD `s * sqrt(w)` when open and zero when closed.
#' Redistribution first divides each open fraction by the sum of open
#' fractions. This leaves gate probabilities unchanged. A nested split
#' uses the SD its parent actually passes on. Under mean variance,
#' multiply the incoming SD by the square root of the number of children
#' before applying these rules.
#'
#' [bt_allocation_tree()] checks how the splits refer to each other.
#' Each child can feed one further split and each block has one owner.
#' [bt_variance_allocation()] requires a gate and no simplex weights for a
#' single child. For example, with variance 10 and shares 0.6 and 0.4,
#' closing the second gate gives variances 6 and 0 under removal or
#' 10 and 0 under redistribution.
#'
#' @returns A list describing the requested priors (`bt_random`), block
#' (`bt_random_block`), covariance (`bt_random_covariance`), LKJ law
#' (`bt_lkj`), monitoring (`bt_monitor`),
#' variance split (`bt_allocation`) or parent reference (`bt_allocation_ref`).
#' @seealso [prior()], [random_sd_source()], [bt_variance_allocation()]
#' @examples
#' sd_prior <- prior(
#'   "normal", list(mean = 0, sd = 0.5),
#'   truncation = list(lower = 0, upper = Inf)
#' )
#' cor_prior <- prior("normal", list(mean = 0, sd = 0.5))
#'
#' # One SD prior used for every random-effect block.
#' prior_random(sd = sd_prior)
#'
#' # Override a named block while keeping a global default.
#' prior_random(
#'   sd = sd_prior,
#'   study = random_block(sd = prior("gamma", list(shape = 2, rate = 2)))
#' )
#'
#' # Declare a block without an explicit correlation prior.
#' prior_random(
#'   study = random_block(sd = sd_prior)
#' )
#'
#' # Scalar-correlation structure with a Fisher-z prior.
#' prior_random(
#'   study_time = random_block(
#'     covariance = random_covariance(
#'       structure = "AR",
#'       sd = sd_prior,
#'       cor = cor_prior,
#'       cor_scale = "fisher_z"
#'     )
#'   )
#' )
#'
#' # Divide the total heterogeneity between studies and outcomes.
#' prior_random(
#'   random_variance_allocation(
#'     name = "heterogeneity",
#'     display_name = "",
#'     terms = c(study = "study", outcome = "outcome"),
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   )
#' )
#'
#' # Allocate variance across the SD components of one block.
#' prior_random(
#'   random_variance_allocation(
#'     name = "study_components",
#'     terms = "study",
#'     target = "sd_component",
#'     scale = "mean_variance",
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   )
#' )
#'
#' # A child allocation can split one inherited variance budget.
#' prior_random(
#'   random_variance_allocation(
#'     name = "total_re",
#'     terms = c(nested = "nested", simple = "study"),
#'     sd = sd_prior,
#'     weights = prior("dirichlet", list(alpha = c(1, 1)))
#'   ),
#'   random_variance_allocation(
#'     name = "nested_split",
#'     parent = allocation_ref("total_re", "nested"),
#'     terms = c("paper", "country"),
#'     weights = prior("dirichlet", list(alpha = c(3, 1)))
#'   )
#' )
#' @rdname prior_random
#' @order 1
prior_random <- function(..., sd = NULL, covariance = NULL, cor = NULL, monitor = random_monitor(),
                          allocation = NULL, parameterization = NULL) {
  blocks <- list(...)
  split <- vapply(blocks, inherits, logical(1), "bt_allocation")
  if (any(split)) {
    if (!is.null(allocation)) .model_stop("Declare allocations only once.")
    allocation <- blocks[split]
    blocks <- blocks[!split]
  }
  if (length(blocks) && (!.valid_ids(names(blocks)) || !all(vapply(blocks,inherits,logical(1),"bt_random_block")))) {
    .model_stop("Supply named random_block declarations.")
  }
  .proper_sd(sd)
  .random_record("bt_random", blocks=blocks, sd=sd, covariance=covariance, cor=cor, monitor=monitor,
                 allocation=allocation, parameterization=parameterization)
}

# Each matrix in the sum has a fixed row layout. Its coefficient is a
# mathematical expression built from internal names and numeric constants.
# Generate JAGS and evaluate in R from those same expressions.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Covariance of random coefficients in observation order
#'
#' Compiles the basis used by `bt_covariance_at()`, `bt_covariance_code()` and `bt_correlation_factor()`.
#'
#' @section Model and estimand of a random block:
#' Given the scales and correlations, let \eqn{b_i} be a centered vector of
#' \eqn{p} random coefficients at observation \eqn{i}, with cross-covariance
#' \eqn{G_{ih}DRD} with \eqn{b_h}. Here \eqn{G} is `groups`, \eqn{D=\mathrm{diag}(d)}
#' contains SD multipliers and \eqn{R} is a correlation matrix. In units of
#' the common variance the target is
#' \deqn{K_{ih}=\mathrm{Cov}(Z_i b_i,Z_h b_h)=G_{ih} Z_i D R D Z_h^\top.}
#' `id` and `diag` use \eqn{R=I}. In `cs` and `hcs` each off-diagonal is
#' \eqn{\rho}, in `ar` and `har` it is \eqn{\rho^{|j-k|}}, and in `car` it is
#' \eqn{\rho^{|t_j-t_k|}} for `index` \eqn{t}. In `us` the free correlations have
#' the LKJ density proportional to \eqn{|R|^{\eta-1}} by default, with an identity
#' block for the columns of each unit. Two axes can instead use a scalar law.
#' A caller supplying separate axis SDs determines the scales directly.
#'
#' @section Derivation:
#' 1. For `us`, `diag`, `hcs` and `har` with \eqn{q>1} distinct SDs,
#'    `share` ratios give Dirichlet `proportions` \eqn{P} by the construction
#'    in `bt_program()`. For `sd_index` \eqn{a(j)}, set
#'    \eqn{d_j=\sqrt{mP_{a(j)}}}, where `variance_multiplier` \eqn{m=q} for
#'    mean variance or \eqn{1} for total variance. Other blocks use \eqn{d_j=1}.
#'    For a caller-supplied plan with `axis_ids`, `evaluate_covariance_factors()`
#'    divides the distinct SDs by their RMS \eqn{\sqrt{\sum_a s_a^2/q}}.
#'    For zero covariance with all SDs zero, it uses denominator one
#'    and returns zero multipliers by convention.
#' 2. Scalar bounds are \eqn{(l,1)}, with \eqn{l=-1/(p-1)} for compound symmetry
#'    from eigenvalues \eqn{1-\rho,1+(p-1)\rho}, \eqn{l=0} for continuous time
#'    (zero allowed), and \eqn{l=-1} otherwise. The default scalar density
#'    is \eqn{1/(1-l)}. For a supplied density on Fisher or logit coordinates
#'    `.correlation_law()` uses the inverse link and its absolute derivative
#'    \deqn{z=\mathrm{atanh}(\rho),\quad z'=1/(1-\rho^2),\qquad z=\log[(\rho-l)/(1-\rho)],\quad z'=\frac{1-l}{(\rho-l)(1-\rho)}.}
#'    A point maps with its full mass.
#' 3. The vine has the columns of a unit in successive rows (`vine_order`). Row
#'    \eqn{i} has \eqn{n_i} rows before its unit (`vine_first` minus one) and
#'    \eqn{n_i} free correlations. Partial correlations \eqn{c_{ij}=2u_{ij}-1}
#'    give a point of the unit ball,
#'    \deqn{y_{ij}=h_{ij}c_{ij},\quad h_{i,j+1}=h_{ij}\sqrt{1-c_{ij}^2}\quad(j\le n_i),\qquad L_{ii}=h_{i,n_i+1}.}
#'    For the first column of a unit \eqn{L_{ij}=y_{ij}}. Otherwise the row must be
#'    orthogonal to the \eqn{s} earlier rows of its unit. Apply for each of
#'    them, from the last to the first, with \eqn{a=0} at the start and for
#'    \eqn{j=1,\dots,n_i} the rotations
#'    \deqn{(y_j,a)\leftarrow(y_j\sqrt{1-c_{tj}^2}-c_{tj}a,\;a\sqrt{1-c_{tj}^2}+c_{tj}y_j),\qquad L_{it}=-a.}
#'    Before the rotations of the rows that precede it, row \eqn{t} is
#'    \eqn{(y_t,L_{tt})}. It is orthogonal to \eqn{(y',L_{it})}, because the
#'    rotations map \eqn{(0,1)} to \eqn{(-y_t,L_{tt})} and \eqn{(y,0)} to
#'    \eqn{(y',-L_{it})}. They keep the norm, so that \eqn{R=LL^\top} has the unit diagonal,
#'    the identity blocks and \eqn{|R|=\prod_i L_{ii}^2=\prod_{i,j\le n_i}(1-c_{ij}^2)}.
#' 4. Map the ball of row \eqn{i} to its free correlations. The earlier rows
#'    of its unit are orthonormal, so the volume of this linear map is
#'    \eqn{\prod_{m<i}L_{mm}}, as without units. In total \eqn{L_{ii}} has the
#'    exponent \eqn{2(\eta-1)+p-i}, and \eqn{y_i} the density proportional to
#'    \eqn{(1-\|y_i\|^2)^{\eta-1+(p-i)/2}} on the ball of dimension \eqn{n_i},
#'    independent of the other rows. Hence the partial correlations are
#'    independent with \eqn{a_{ij}=\eta+(p-i+n_i-j)/2} and
#'    \deqn{f(c)=\frac{(1-c^2)^{a_{ij}-1}}{2^{2a_{ij}-1}\mathrm B(a_{ij},a_{ij})}.}
#'    Since \eqn{dc/du=2}, each `cpc` primitive is
#'    \eqn{\mathrm{Beta}(a_{ij},a_{ij})}. A column without a unit has
#'    \eqn{n_i=i-1} and \eqn{a_{ij}=\eta+(p-j-1)/2}. For \eqn{p=2,\eta=1} this
#'    gives a uniform correlation. Undo the permutation for `corr`.
#' 5. For each stored pair \eqn{j\ge k}, `expressions` gives \eqn{d_jd_kR_{jk}}.
#'    With columns \eqn{z_j} of `Z`, its matrix in `kernels` is
#'    \deqn{G\odot[z_j z_k^\top+\mathbf{1}_{j\ne k}z_k z_j^\top].}
#'    Summing these terms expands \eqn{K}. Native and R evaluation return the
#'    same weights, column multipliers and pair correlations.
#'
#' @section What must not change:
#' Count a shared SD once. Retain the full dimension in the vine shapes.
#' Symmetrize only off-diagonal kernels. Apply the common scale outside this plan.
#'
#' @section Decisions:
#' `2026-10-30-centered-factors-are-exchangeable-units`.
#' A unit shares one SD and has zero internal correlations. The restricted
#' LKJ law retains correlations with other columns.
#'
#' @section Checks:
#' * `tests/testthat/test-covariance.R`
#' * `tests/testthat/test-exchangeable.R`
#' * `tests/testthat/test-maths-allocation.R`
#' * `maths/checks/covariance-orbit.wl`
#'
#' @param Z,groups Coefficient design and row covariance of group memberships.
#' @param structure,correlation,cor_scale Covariance family, correlation prior and its scale.
#' @param labels,index Column identities and continuous times.
#' @param weights,allocation Dirichlet concentrations and SD convention.
#' @param design,units Training design and exchangeable columns.
#' @return A plan of primitive laws, fixed kernels, expressions and factor information.
#' @name bt_covariance
#' @noRd
NULL

#' Compile a random coefficient covariance
#'
#' Resolve a design and group kernel into a common set of matrices and scalar weights. Evaluate the same expressions in JAGS or on named R draws. For heterogeneous variances the default mean component variance
#' is one before multiplication by the squared block scale.
#'
#' @param Z Numeric coefficient design with one row per observation.
#' @param groups Positive semidefinite covariance of group memberships, expanded to the rows of Z.
#' @param structure Use `"us"` for unrestricted covariance, `"diag"` for
#'   uncorrelated coefficients with distinct SDs or `"id"` for a common SD
#'   without correlations. `"cs"` uses a common correlation, `"ar"` raises
#'   the correlation to the distance in column positions and `"car"` uses
#'   the absolute difference in `index`. `"hcs"` and `"har"` allow
#'   heterogeneous SDs in the corresponding structures.
#' @param correlation Scalar prior or an LKJ declaration for an unrestricted correlation matrix.
#' @param labels Unique names of coefficient axes.
#' @param index One distinct finite numeric position per column for `"car"`.
#' @param allocation Optional SD-component declaration for the block. Under total variance, squared multipliers sum to one. The default mean-variance convention sets their mean to one. These sums and means use one contribution per distinct SD. Pass concentrations separately in `weights`. This function
#'   reads the scale and name of the allocation.
#' @param weights One positive Dirichlet concentration per distinct SD in
#'   `sd_labels` order. Names do not reorder the entries. The default
#'   gives each SD concentration one. Supply this only for heterogeneous
#'   structures with multiple SDs.
#' @param design Optional training design for prediction.
#' @param units List of exchangeable units in a diagonal or unrestricted
#'   coefficient design. Each unit declares a unique `label`, design
#'   `columns`, level `cells` and a matrix of cell `weights`.
#'   Its columns share one SD and have zero mutual correlations.
#' @param cor_scale Scale of a scalar prior. Use `"cor"` for a raw correlation
#'   (the default here), `"fisher_z"` for its inverse hyperbolic tangent
#'   or `"logit"` for the log odds after rescaling its range to the unit interval.
#' @param plan A resolved covariance declaration.
#' @param draws Numeric matrix of draws with columns named by plan coordinates.
#' @param program A \code{\link{bt_program}} that receives the correlation coordinates.
#' @param prefix Start of the names of these coordinates.
#' @param inclusion Probability in `(0, 1]` to include all correlations of an unrestricted matrix with
#'   one gate, whose name is the `prefix` followed by `correlated`. The effects of
#'   a model without them are uncorrelated.
#' @param label Label of this gate, by default its name.
#'
#' @details
#' For `p` columns the lower correlation limit is `-1/(p-1)` for
#' compound symmetry, zero for continuous autoregression and minus one
#' otherwise. The upper limit is one. A point prior must be interior
#' except that continuous autoregression allows zero. Bound a raw or
#' Fisher z prior to the admissible range before supplying it.
#' By default a scalar correlation is uniform over this range and an
#' unrestricted matrix uses LKJ(1). An unrestricted matrix with more
#' than two columns requires an LKJ law if correlations are estimated.
#'
#' The plan maps each design coordinate to `sd_labels` via
#' `sd_index`. With units the LKJ density applies to the correlation matrices
#' with an identity block for each unit, so that the correlations of
#' columns from different units are free.
#' Covariance evaluation returns SD multipliers in original design order.
#'
#' @returns `bt_covariance()` returns a locked `bt_covariance` plan.
#' `bt_covariance_at()` returns matrices `weights`, `sd` and `cor` with
#' one row per draw. Columns of `sd` are coefficient SD multipliers.
#' The other matrices follow `plan$pairs`, including the diagonal.
#' Each kernel weight is the correlation times both SD multipliers.
#' `bt_covariance_code()` returns these expressions in kernel order.
#' `bt_correlation_factor` returns the names of the entries of the lower Cholesky
#' factor of the correlation matrix, with `"0"` for entries that are always zero.
#'
#' @examples
#' Z <- cbind(one = 1, x = c(-1, 0, 1))
#' p <- bt_covariance(Z, matrix(1,3,3), "us")
#' bt_covariance_code(p)
#' @rdname bt_covariance
#' @order 1
bt_covariance <- function(Z, groups, structure, correlation = NULL, labels = colnames(Z),
                           index = NULL, weights = NULL, design = NULL, cor_scale = "cor",
                           allocation = NULL, units = list()) {
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z)) || !ncol(Z) ||
      !is.matrix(groups) || !identical(dim(groups),rep(nrow(Z),2L)) || !isSymmetric(groups) ||
      any(!is.finite(groups))) .model_stop("Invalid random coefficient design or group covariance.")
  ev <- eigen(groups, symmetric = TRUE, only.values = TRUE)$values
  max_ev <- max(abs(ev))
  tol <- if (max_ev == 0) 0 else -64 * max(1, nrow(groups)) * .Machine$double.eps * max_ev
  if (min(ev) < tol) {
    .model_stop("The group covariance matrix must be positive semidefinite.")
  }
  structure <- match.arg(structure,c("us","diag","id","cs","hcs","ar","har","car"))
  p <- ncol(Z)
  if (!.valid_ids(labels) || length(labels) != p) .model_stop("Missing random coefficient identities.")
  # A leaf is a single SD source. The coefficient design, kernels and
  # emitted expressions always retain the original p-column ordering.
  if (!is.list(units) || (length(units) && !structure %in% c("us","diag"))) {
    .model_stop("Exchangeable coefficient units require a diagonal or unrestricted block.")
  }
  sd_axis <- labels
  assigned <- logical(p)
  for (unit in units) {
    if (!is.list(unit)) .model_stop("Each coefficient unit must be a named list.")
    columns <- unit$columns
    if (!is.numeric(columns) || !length(columns) || any(!columns %in% seq_len(p)) ||
        anyDuplicated(columns) || any(assigned[columns]) ||
        !.valid_ids(unit$label) || length(unit$label)!=1L ||
        !.valid_ids(unit$cells) || !is.matrix(unit$weights) || !is.numeric(unit$weights) ||
        !identical(dim(unit$weights),c(length(unit$cells),length(columns))) ||
        any(!is.finite(unit$weights)) || any(rowSums(unit$weights^2)==0)) {
      .model_stop("Declare disjoint coefficient columns, one SD label and a weight row per unit cell.")
    }
    assigned[columns] <- TRUE
    sd_axis[columns] <- unit$label
  }
  sd_labels <- unique(sd_axis)
  q <- length(sd_labels)
  if (q != sum(!assigned)+length(units)) .model_stop("Each SD component requires a distinct name.")
  sd_index <- match(sd_axis,sd_labels)
  # The vine has the columns of a unit next to each other and a largest unit
  # first. 'vine_first' is the position of the first column of each unit.
  owner <- seq_len(p)
  if (structure=="us") for (unit in units) owner[unit$columns] <- unit$columns[1L]
  size <- tabulate(owner,p)
  lead <- if (any(size>1L)) which.max(size) else owner[1L]
  vine_order <- unlist(lapply(unique(c(lead,owner)),function(j) which(owner==j)))
  vine_first <- match(owner[vine_order],owner[vine_order])
  heterogeneous <- structure %in% c("us","diag","hcs","har") && q > 1L
  if ((!is.null(weights) || !is.null(allocation)) && !heterogeneous) {
    .model_stop("Variance shares require distinct SD components.")
  }
  if (!is.null(allocation) && (!inherits(allocation,"bt_allocation") ||
      allocation$target != "sd_component")) .model_stop("Expected an SD component allocation.")
  variance_multiplier <- if (identical(allocation$scale, "total_variance")) 1L else q
  if (structure == "car" && (!is.numeric(index) || length(index) != p || any(!is.finite(index)) ||
                             anyDuplicated(index))) .model_stop("Specify distinct numeric distances for CAR.")
  if (inherits(correlation, "bt_lkj") && structure != "us") .model_stop("Use LKJ with an unrestricted matrix.")
  laws <- list()
  one <- rep(list(1),q)
  proportions <- one
  if (heterogeneous) {
    if (is.null(weights)) weights <- rep(1,q)
    if (!is.numeric(weights) || length(weights)!=q || any(!is.finite(weights) | weights<=0)) {
      .model_stop("Use positive Dirichlet concentrations matching the SD components.")
    }
    remaining <- 1
    for (j in seq_len(q-1L)) {
      id <- paste0("share",j)
      laws[[id]] <- prior("beta",list(weights[j],sum(weights[(j+1L):q])))
      proportions[[j]] <- substitute(a * b, list(a=remaining,b=as.name(id)))
      remaining <- substitute(a * (1-b), list(a=remaining,b=as.name(id)))
    }
    proportions[[q]] <- remaining
  }
  multipliers <- if (heterogeneous) lapply(proportions,function(w) substitute(sqrt(p*w),list(p=variance_multiplier,w=w))) else one
  multipliers <- multipliers[sd_index]
  corr <- matrix(vector("list",p*p),p,p)
  for (j in seq_len(p)) corr[[j,j]] <- 1
  scalar <- NULL
  eta <- NULL
  L <- NULL
  if (q>1L && !structure %in% c("diag","id")) {
    unit_vine <- length(units)>0L && (is.null(correlation) || inherits(correlation,"bt_lkj"))
    if (structure == "us" && (p>2L || unit_vine || inherits(correlation,"bt_lkj") && correlation$eta!=1)) {
      if (!is.null(correlation) && !inherits(correlation,"bt_lkj")) .model_stop("Use prior_lkj for an unrestricted correlation matrix.")
      eta <- if (is.null(correlation)) 1 else correlation$eta
      # In the canonical partial-correlation parameterization, entries in
      # column j have symmetric beta shape eta + (p-j-1)/2.
      L <- matrix(vector("list",p*p),p,p)
      # A column has one partial correlation with each column before its
      # unit. Rotations make it orthogonal to the earlier columns of the unit.
      # Return the resulting R to physical design order.
      partials <- vector("list",p)
      for (i in seq_len(p)) {
        before <- seq_len(vine_first[i]-1L)
        remainder <- 1
        for (j in before) {
          id <- paste0("cpc",i,"x",j)
          laws[[id]] <- prior("beta",as.list(rep(eta+(p-i+length(before)-j)/2,2L)))
          cpc <- substitute(2*x-1,list(x=as.name(id)))
          partials[[i]][[j]] <- cpc
          L[[i,j]] <- substitute(x*s,list(x=cpc,s=remainder))
          remainder <- substitute(s*sqrt(1-x*x),list(s=remainder,x=cpc))
        }
        L[[i,i]] <- remainder
        for (previous in rev(setdiff(seq_len(i-1L),before))) {
          carry <- NULL
          for (j in before) {
            at <- list(x=partials[[previous]][[j]],z=L[[i,j]],a=carry)
            if (is.null(carry)) {
              L[[i,j]] <- substitute(z*sqrt(1-x*x),at)
              carry <- substitute(x*z,at)
            } else {
              L[[i,j]] <- substitute(z*sqrt(1-x*x)-x*a,at)
              carry <- substitute(a*sqrt(1-x*x)+x*z,at)
            }
          }
          if (!is.null(carry)) L[[i,previous]] <- substitute(-a,list(a=carry))
        }
        for (j in before) {
          terms <- which(!vapply(L[j,seq_len(j)],is.null,NA))
          products <- lapply(terms,function(k) substitute(a*b,list(a=L[[i,k]],b=L[[j,k]])))
          pair <- vine_order[c(i,j)]
          corr[[max(pair),min(pair)]] <- Reduce(function(x,y) substitute(a+b,list(a=x,b=y)),products)
        }
      }
    } else {
      lower <- switch(structure, cs=,hcs= -1/(p-1L), car=0, -1)
      if (is.null(correlation) || inherits(correlation,"bt_lkj")) {
        correlation <- prior("uniform",list(lower,1))
      } else if (cor_scale != "cor") {
        correlation <- .correlation_law(correlation, cor_scale, lower)
      }
      if (!inherits(correlation,"bt_law") || correlation$lower < lower || correlation$upper > 1 ||
          (correlation$distribution == "point" && (correlation$upper >= 1 ||
           (structure!="car" && correlation$lower <= lower)))) .model_stop("Invalid correlation support.")
      if (structure == "us") .check_sign_free(correlation, if (length(units)) units else if (!is.null(design)) bt_random_units(design))
      scalar <- "correlation"
      laws[[scalar]] <- correlation
      for (i in 2:p) for (j in seq_len(i-1L)) {
        lag <- if (structure=="car") abs(index[i]-index[j]) else if (structure %in% c("ar","har")) i-j else 1
        corr[[i,j]] <- substitute(correlation^h,list(h=lag))
      }
      L <- .structured_factor(structure,p,index)
    }
  } else if (!is.null(correlation)) .model_stop("This random block has no correlation parameter.")
  kernels <- expressions <- list()
  pairs <- matrix(integer(),0L,2L)
  for (i in seq_len(p)) for (j in seq_len(i)) {
    cij <- corr[[i,j]]
    if (is.null(cij)) next
    kernel <- tcrossprod(Z[,i],Z[,j])
    if (i!=j) kernel <- kernel+t(kernel)
    pairs <- rbind(pairs,c(i,j))
    kernels[[length(kernels)+1L]] <- unname(kernel*groups)
    expressions[[length(expressions)+1L]] <- substitute(a*b*c,list(a=multipliers[[i]],b=multipliers[[j]],c=cij))
  }
  native_structure <- match(structure, c("us", "diag", "id", "cs", "hcs", "ar", "har", "car")) - 1L
  share_names <- if (heterogeneous) paste0("share", seq_len(q - 1L)) else character()
  use_vine <- is.null(scalar) && q > 1L && !structure %in% c("diag", "id")
  cpc <- if (use_vine) cbind(rep(seq_len(p), vine_first - 1L), sequence(vine_first - 1L)) else matrix(integer(), 0L, 2L)
  native_plan <- list(
    structure = as.integer(native_structure),
    p = as.integer(p),
    q = as.integer(q),
    heterogeneous = isTRUE(heterogeneous),
    use_vine = isTRUE(use_vine),
    variance_multiplier = as.numeric(variance_multiplier),
    sd_index = as.integer(sd_index - 1L),
    vine_order = as.integer(vine_order - 1L),
    vine_first = as.integer(vine_first - 1L),
    car_index = if (structure == "car") as.numeric(index) else numeric(0),
    pair_i = as.integer(pairs[, 1L] - 1L),
    pair_j = as.integer(pairs[, 2L] - 1L),
    share_names = share_names,
    cor_name = if (is.null(scalar)) "" else scalar,
    cpc_i = as.integer(cpc[, 1L] - 1L),
    cpc_j = as.integer(cpc[, 2L] - 1L),
    cpc_names = paste0("cpc", cpc[, 1L], "x", cpc[, 2L], recycle0 = TRUE)
  )
  bt_record("bt_covariance",list(laws=laws,kernels=kernels,expressions=expressions,Z=Z,pairs=pairs,design=design,
    multipliers=multipliers, variance_multiplier=variance_multiplier, allocation_name=allocation$name,
    sd_labels=sd_labels, sd_index=sd_index, units=units, vine_order=vine_order, lkj_eta=eta,
    correlation=corr, factor=L, labels=labels, type=structure, cor_id=scalar, native_plan=native_plan,
    cor_label=if (!is.null(scalar) && structure=="us") paste0("rho(",labels[1L],",",labels[2L],")") else "rho"))
}

# The deviations of two levels are u and -u, so that the sign of their
# correlation depends on the order of the levels
.check_sign_free <- function(correlation, units) {
  signed <- Filter(function(unit) any(unit$weights < 0) && any(unit$weights > 0), units)
  if (!length(signed) || .symmetric_law(correlation)) return(invisible())
  term <- signed[[1L]]$label
  .model_stop(paste0("The correlation with ", term, " needs a prior that is symmetric around zero, because its sign depends on the order of the two levels. ",
                     "Use treatment contrasts for a prior of the correlation with the difference between the levels."))
}

# Whether a law is symmetric around zero. Each component of a mixture needs a reflected one
# with the same probability. The laws are compared by their quantiles, which points have, too.
.symmetric_law <- function(law) {
  laws <- if (inherits(law, "bt_mixture")) law$laws else list(law)
  weights <- if (inherits(law, "bt_mixture")) law$probability else 1
  p <- c(10^-(8:4), seq(.0005, .4995, .001))
  low <- vapply(laws, bt_quantile, numeric(length(p)), p = p)
  high <- vapply(laws, bt_quantile, numeric(length(p)), p = 1 - p)
  own <- rbind(low, high)
  reflected <- -rbind(high, low)
  all(vapply(seq_along(laws), function(i) {
    same <- function(x) sum(weights[apply(abs(x - own[, i]), 2L, max) <= 1e-8])
    abs(same(own) - same(reflected)) <= 1e-12
  }, NA))
}

# The Cholesky factor of a matrix with one correlation. It is finite for all
# correlations of the closed support. A continuous process needs sorted times.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Triangular factor of a one-parameter correlation
#'
#' Builds the analytic factor for `bt_covariance()` in design order.
#'
#' @section Model and estimand of the innovation loadings:
#' For standardized effects \eqn{X=L\epsilon} with independent unit-variance
#' innovations, seek lower triangular \eqn{L} with nonnegative diagonal and
#' \eqn{LL^\top=R}. Off-diagonals of \eqn{R} are \eqn{\rho} for compound symmetry
#' and two-axis `us`, or \eqn{\rho^{|t_i-t_j|}} for autoregression.
#'
#' @section Derivation:
#' 1. With increasing `time` (integer positions in discrete time),
#'    \eqn{X_i=\rho^{t_i-t_{i-1}}X_{i-1}+a_i\epsilon_i} gives unit variance
#'    for `root` \eqn{a_i=\sqrt{1-\rho^{2(t_i-t_{i-1})}}}, \eqn{a_1=1}.
#'    Iterating multiplies the intervening powers, so
#'    \eqn{L_{ij}=a_j\rho^{t_i-t_j}} below the diagonal and \eqn{L_{ii}=a_i}.
#' 2. For compound symmetry let \eqn{A_k=1+k\rho}. After eliminating \eqn{j-1}
#'    columns the common subtracted covariance is
#'    \eqn{(j-1)\rho^2/A_{j-2}}, since the preceding block maps the ones
#'    vector to \eqn{A_{j-2}} times itself. Subtract this from one and
#'    from \eqn{\rho}, then divide the latter by the square root of the former:
#'    \deqn{L_{jj}=\sqrt{\frac{(1-\rho)A_{j-1}}{A_{j-2}}},\qquad L_{ij}=\rho\sqrt{\frac{1-\rho}{A_{j-2}A_{j-1}}}\quad(i>j>1).}
#'    Column one starts with one followed by \eqn{\rho}. The simplified
#'    expressions extend to singular endpoints by continuity.
#'
#' @section What must not change:
#' Only sorted continuous times admit this recursion in physical order.
#' Keep negative discrete correlations and their lag parity.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-covariance.R`
#' * `tests/testthat/test-maths-allocation.R`
#' * `maths/checks/covariance-orbit.wl`
#'
#' @param structure,p,index Family, dimension and time coordinates.
#' @return A matrix of expressions or NULL for unsorted continuous times.
#' @noRd
.structured_factor <- function(structure, p, index) {
  if (structure=="car" && is.unsorted(index)) return(NULL)
  time <- if (structure=="car") index else seq_len(p)
  L <- matrix(vector("list",p*p),p,p)
  L[[1L,1L]] <- 1
  for (i in 2:p) for (j in seq_len(i)) {
    L[[i,j]] <- if (structure %in% c("ar","har","car")) {
      root <- if (j>1L) substitute(sqrt(1-correlation^h),list(h=2*(time[j]-time[j-1L])))
      if (i==j) root else {
        power <- substitute(correlation^h,list(h=time[i]-time[j]))
        if (is.null(root)) power else substitute(a*b,list(a=power,b=root))
      }
    } else if (j==1L) quote(correlation) else {
      at <- list(j=j-1,k=j-2)
      if (i==j) substitute(sqrt((1-correlation)*(1+j*correlation)/(1+k*correlation)),at) else
        substitute(correlation*sqrt((1-correlation)/((1+k*correlation)*(1+j*correlation))),at)
    }
  }
  L
}

# The Cholesky factor of a plan's correlation matrix as quantities of a
# program, in the order of the plan's labels. The coordinates of the
# correlations get names that start with 'prefix'. The factor does not
# involve SDs, so that a zero SD removes a row and keeps the correlations of
# the others. One gate 'correlated' can include all correlations of an
# unrestricted matrix. When it is closed, their coordinates keep their priors.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Correlation loadings with a shared switch
#'
#' Adds correlation coordinates of `bt_covariance()` to `bt_program()`.
#'
#' @section Model and estimand of the correlation factor in design order:
#' For \eqn{G\sim\mathrm{Bernoulli}(p)} independent of an unrestricted
#' correlation \eqn{R}, the requested lower factor satisfies
#' \deqn{LL^\top=(1-G)I+GR.}
#' Other structures use \eqn{G=1}. The SDs of the effects enter separately.
#'
#' @section Derivation:
#' 1. Multiply a scalar correlation by `gate`. For a vine replace each
#'    primitive \eqn{u} by \eqn{1/2+G(u-1/2)} so the partial becomes \eqn{G(2u-1)}.
#'    A closed gate therefore gives identity and leaves the prior intact.
#' 2. Use `plan`'s factor when `ordered`. Otherwise for target entries
#'    \eqn{C_{ij}} subtract the products in the earlier shared columns `both`:
#'    \deqn{v=C_{ij}-\sum_{k<j}L_{ik}L_{jk},\qquad L_{jj}=\sqrt v\ (i=j),\quad L_{ij}=v/L_{jj}\ (i>j).}
#'    This solves the row inner products after a permutation or for unsorted times.
#'
#' @section What must not change:
#' Permuting a triangular factor need not yield a triangular factor.
#' A zero SD must leave the other correlations unchanged.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-covariance.R`
#' * `tests/testthat/test-maths-allocation.R`
#'
#' @param program,plan Destination and resolved covariance plan.
#' @param prefix,label Coordinate prefix and optional gate label.
#' @param inclusion Probability of including all correlations together.
#' @return A matrix of node names with structural zeros.
#' @name bt_correlation_factor
#' @noRd
NULL

#' @rdname bt_covariance
#' @order 4
bt_correlation_factor <- function(program, plan, prefix, inclusion = 1, label = NULL) {
  if (!inherits(program,"bt_program") || !inherits(plan,"bt_covariance") || !.valid_ids(prefix) || length(prefix) != 1L) {
    .model_stop("Supply a program, a covariance plan and a prefix of the coordinates.")
  }
  ids <- setdiff(names(plan$laws),plan$native_plan$share_names)
  if (!is.numeric(inclusion) || length(inclusion)!=1L || !isTRUE(inclusion>0 && inclusion<=1)) {
    .model_stop("Use a positive probability to include the correlations.")
  }
  if (!is.null(label) && (!.valid_ids(label) || length(label)!=1L)) .model_stop("Use one name as the label of the gate.")
  if (inclusion<1 && (plan$type!="us" || !length(ids))) .model_stop("Only the correlations of an unrestricted matrix have an inclusion.")
  # An error leaves the program unchanged.
  new <- paste0(prefix,c(ids,if (inclusion<1) "correlated"),recycle0=TRUE)
  if (any(make.names(new)!=new) || any(new %in% names(program$priors))) {
    .model_stop(paste0("The names of the correlations' coordinates, ",paste0("'",new,"'",collapse=", "),", must be syntactic and new in the program."))
  }
  names <- lapply(stats::setNames(nm=ids),function(id) as.name(program$primitive(paste0(prefix,id),plan$laws[[id]])))
  if (inclusion<1) {
    gate <- paste0(prefix,"correlated")
    gate <- program$primitive(gate,prior("point",list(1)),inclusion,if (is.null(label)) gate else label)
    # A partial correlation is 2x - 1.
    names <- lapply(names,function(x) as.name(program$define(sprintf(if (is.null(plan$cor_id)) "0.5 + %s * (%s - 0.5)" else "%s * %s",gate,as.character(x)))))
  }
  write <- function(x) paste(deparse(do.call(substitute,list(x,names)),width.cutoff=500L,control="keepNA"),collapse=" ")
  p <- length(plan$labels)
  out <- matrix("0",p,p)
  # The partial correlations give the factor in their own order.
  ordered <- !is.null(plan$factor) && identical(as.integer(plan$vine_order),seq_len(p))
  for (i in seq_len(p)) for (j in seq_len(i)) {
    entry <- if (ordered) plan$factor[[i,j]] else plan$correlation[[i,j]]
    value <- if (is.null(entry)) "0" else write(entry)
    if (!ordered && j>1L) {
      both <- which(out[i,seq_len(j-1L)]!="0" & out[j,seq_len(j-1L)]!="0")
      if (length(both)) value <- sprintf("(%s) - (%s)",value,paste(out[i,both],"*",out[j,both],collapse=" + "))
    }
    if (value=="0") next
    if (!ordered) value <- if (i==j) sprintf("sqrt(%s)",value) else sprintf("(%s) / %s",value,out[j,j])
    out[i,j] <- program$define(value)
  }
  out
}

# See bt_covariance() for the model and derivation.
#' @rdname bt_covariance
#' @order 2
bt_covariance_at <- function(plan, draws) {
  if (!inherits(plan,"bt_covariance") || !is.matrix(draws) || !is.numeric(draws)) {
    .model_stop("Missing or ambiguous covariance coordinates.")
  }
  if (length(plan$laws)) {
    if (is.null(colnames(draws)) || anyDuplicated(colnames(draws)) ||
        !all(names(plan$laws) %in% colnames(draws))) {
      .model_stop("Missing or ambiguous covariance coordinates.")
    }
    needed <- draws[, names(plan$laws), drop = FALSE]
    if (any(!is.finite(needed))) .model_stop("Covariance draw coordinates must be finite.")
    if (!is.null(plan$cor_id) && plan$cor_id %in% colnames(needed)) {
      r_vals <- needed[, plan$cor_id]
      p_dim <- length(plan$labels)
      r_lo <- if (plan$type == "car") 0 else if (plan$type %in% c("cs", "hcs")) -1 / (p_dim - 1) else -1
      r_hi <- 1
      bad <- r_vals < r_lo | r_vals > r_hi
      if (any(bad)) {
        .model_stop(sprintf("Correlation coordinate '%s' is outside the admissible domain [%g, %g].",
                            plan$cor_id, r_lo, r_hi))
      }
    }
  } else {
    if (!is.null(colnames(draws)) && anyDuplicated(colnames(draws))) {
      .model_stop("Missing or ambiguous covariance coordinates.")
    }
    needed <- matrix(numeric(0), nrow(draws), 0L)
  }
  np <- plan$native_plan
  if (!is.null(np)) {
    if (!is.double(needed)) storage.mode(needed) <- "double"
    cols <- colnames(needed)
    has_axis <- length(plan$axis_ids) > 0L
    share_cols <- if (!has_axis && length(np$share_names)) as.integer(match(np$share_names, cols) - 1L) else integer(0)
    axis_cols <- if (has_axis) as.integer(match(plan$axis_ids, cols) - 1L) else integer(0)
    cor_col <- if (nzchar(np$cor_name)) as.integer(match(np$cor_name, cols) - 1L) else -1L
    cpc_col <- if (length(np$cpc_names)) as.integer(match(np$cpc_names, cols) - 1L) else integer(0)
    if (!anyNA(share_cols) && !anyNA(axis_cols) && !is.na(cor_col) && !anyNA(cpc_col)) {
      spec <- list(
        structure = np$structure,
        p = np$p,
        q = np$q,
        heterogeneous = if (has_axis) FALSE else np$heterogeneous,
        use_vine = np$use_vine,
        variance_multiplier = np$variance_multiplier,
        sd_index = np$sd_index,
        vine_order = np$vine_order,
        vine_first = np$vine_first,
        car_index = np$car_index,
        pair_i = np$pair_i,
        pair_j = np$pair_j,
        share_cols = share_cols,
        axis_cols = axis_cols,
        cor_col = cor_col,
        cpc_i = np$cpc_i,
        cpc_j = np$cpc_j,
        cpc_col = cpc_col
      )
      return(.Call(C_bt_covariance_eval, spec, needed))
    }
  }
  env <- if (length(plan$laws)) as.list(as.data.frame(needed)) else list()
  evaluate <- function(x) {
    values <- eval(x,env,baseenv())
    if (length(values)==1L) rep(values,nrow(draws)) else values
  }
  combine <- function(x) matrix(unlist(lapply(x,evaluate),use.names=FALSE),nrow(draws))
  list(weights=combine(plan$expressions),sd=combine(plan$multipliers),
       cor=combine(plan$correlation[plan$pairs]))
}

# See bt_covariance() for the model and derivation.
#' @rdname bt_covariance
#' @order 3
bt_covariance_code <- function(plan) {
  if (!inherits(plan,"bt_covariance")) .model_stop("Supply a covariance plan.")
  vapply(plan$expressions, function(x) paste(deparse(x,width.cutoff=500L,control="keepNA"),collapse=" "), "")
}
