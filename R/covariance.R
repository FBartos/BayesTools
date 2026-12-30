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
random_monitor <- function(latent = TRUE, coefficients = FALSE, correlation = TRUE, lkj_primitives = FALSE) {
  .switches(latent, coefficients, correlation, lkj_primitives)
  .random_record("bt_monitor", latent = latent, coefficients = coefficients,
                 correlation = correlation, lkj_primitives = lkj_primitives)
}
random_new_levels <- function(method = c("error", "zero", "sample")) {
  .random_record("bt_new_levels", method = match.arg(method))
}
random_sd_source <- function(source, shape = c("scalar","row"), positive = FALSE) {
  .switches(positive)
  if (!.valid_ids(source) || length(source)!=1L) .model_stop("Supply a scalar SD source ID.")
  .random_record("bt_sd_source", source = source, shape = match.arg(shape), positive = positive)
}
random_covariance <- function(structure = NULL, sd = NULL, cor = NULL, eta = NULL,
                              cor_scale = c("fisher_z","cor","logit")) {
  if (!is.null(cor) && !is.null(eta)) .model_stop("Specify one correlation law.")
  if (!is.null(eta)) cor <- prior_lkj(eta)
  .proper_sd(sd)
  .random_record("bt_random_covariance", structure = structure, sd = sd, cor = cor,
                 cor_scale = if (missing(cor_scale)) NULL else match.arg(cor_scale))
}
random_block <- function(sd = NULL, covariance = NULL, cor = NULL, monitor = NULL,
                         new_levels = NULL, terms = NULL, contrasts = NULL,
                         sd_source = NULL, parameterization = NULL) {
  if (!is.null(sd_source) && (!is.null(sd) || !is.null(covariance$sd))) .model_stop("Duplicate SD source.")
  if (!is.null(covariance) && !inherits(covariance,"bt_random_covariance")) .model_stop("Expected random_covariance().")
  if (!is.null(cor) && !is.null(covariance$cor)) .model_stop("Duplicate correlation prior.")
  .proper_sd(sd)
  .proper_sd(terms)
  .random_record("bt_random_block", sd=sd, covariance=covariance, cor=cor, monitor=monitor,
                 new_levels=new_levels, terms=terms, contrasts=contrasts, sd_source=sd_source,
                 parameterization=parameterization)
}
allocation_ref <- function(allocation_name, component) {
  if (!.valid_ids(allocation_name) || length(allocation_name)!=1L ||
      !.valid_ids(component) || length(component)!=1L) .model_stop("Use named allocation and component IDs.")
  .random_record("bt_allocation_ref", name=allocation_name, component=component)
}
# See bt_variance_allocation() for the model and derivation.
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
prior_random <- function(..., sd = NULL, covariance = NULL, cor = NULL, monitor = random_monitor(),
                          new_levels = random_new_levels(), allocation = NULL, parameterization = NULL) {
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
                 new_levels=new_levels, allocation=allocation, parameterization=parameterization)
}

# Each matrix in the sum has a fixed row layout. Its coefficient is a
# mathematical expression built from internal names and numeric constants.
# Generate JAGS and evaluate in R from those same expressions.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' the LKJ density proportional to \eqn{|R|^{\eta-1}} by default, with identity
#' inside a multi-column unit. Two axes can instead use a scalar law.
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
#' 3. For the vine put the identity unit first (`vine_order`), with
#'    `leading` rows fixed. For every other row \eqn{i}, start `remainder`
#'    \eqn{h_{i1}=1}. A partial correlation \eqn{c_{ij}=2u_{ij}-1} gives
#'    \deqn{L_{ij}=h_{ij}c_{ij},\quad h_{i,j+1}=h_{ij}\sqrt{1-c_{ij}^2}\quad(j<i),\qquad L_{ii}=h_{ii}.}
#'    Each row has squared norm one by telescoping. Thus \eqn{R=LL^\top}
#'    has determinant \eqn{\prod_{i,j<i}(1-c_{ij}^2)} over free pairs.
#' 4. Mapping row \eqn{i} to its free correlations has triangular derivative
#'    with diagonal \eqn{h_{ij}L_{jj}}. A factor \eqn{\sqrt{1-c_{ij}^2}} appears
#'    in \eqn{i-j-1} later entries of that row and \eqn{p-i} later uses of
#'    \eqn{L_{ii}}. Hence the Jacobian contributes exponent \eqn{(p-j-1)/2}
#'    even with fixed leading rows. With \eqn{a_j=\eta+(p-j-1)/2} the
#'    normalized partial density is
#'    \deqn{f(c)=\frac{(1-c^2)^{a_j-1}}{2^{2a_j-1}\mathrm B(a_j,a_j)}.}
#'    Since \eqn{dc/du=2}, each `cpc` primitive is independent
#'    \eqn{\mathrm{Beta}(a_j,a_j)}. For \eqn{p=2,\eta=1} this gives uniform
#'    correlation. Undo the permutation for `corr`.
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
#' Meandif and orthonormal factor terms are exchangeable units (2026-10-30).
#' A unit shares one SD and has zero internal correlations. The restricted
#' LKJ law retains correlations with other columns.
#'
#' @section Checks:
#' * `tests/testthat/test-covariance.R`
#' * `tests/testthat/test-exchangeable.R`
#' * `tests/testthat/test-maths-t3.R`
#' * `maths/checks/covariance-orbit.wl`
#'
#' @param Z,groups Coefficient design and row covariance of group memberships.
#' @param structure,correlation,cor_scale Covariance family, correlation prior and its scale.
#' @param labels,index Column identities and continuous times.
#' @param weights,allocation Dirichlet concentrations and SD convention.
#' @param design,units Training design and exchangeable columns.
#' @return A plan of primitive laws, fixed kernels, expressions and factor information.
#' @noRd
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
  multi <- Filter(function(unit) length(unit$columns)>1L, units)
  if (structure=="us" && length(multi)>1L) {
    .model_stop(paste("A correlated block can contain one multi-column exchangeable unit.",
                      "Use diagonal covariance, separate blocks or independent level contrasts."),
                "BayesTools_random_effects_exchangeable_units_unavailable")
  }
  identity <- if (structure=="us" && length(multi)) multi[[1L]]$columns else integer()
  vine_order <- c(identity,setdiff(seq_len(p),identity))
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
      # Put the unit first in the vine and fix its leading Cholesky
      # block to the identity. All other partials keep their p-axis
      # beta laws. Return the resulting R to physical design order.
      leading <- max(1L,length(identity))
      for (i in seq_len(leading)) L[[i,i]] <- 1
      for (i in seq.int(leading+1L,p)) {
        remainder <- 1
        for (j in seq_len(i-1L)) {
          id <- paste0("cpc",i,"x",j)
          laws[[id]] <- prior("beta",as.list(rep(eta+(p-j-1)/2,2L)))
          cpc <- substitute(2*x-1,list(x=as.name(id)))
          L[[i,j]] <- substitute(x*s,list(x=cpc,s=remainder))
          remainder <- substitute(s*sqrt(1-x*x),list(s=remainder,x=cpc))
        }
        L[[i,i]] <- remainder
        for (j in seq_len(i-1L)) {
          terms <- if (j<=leading) j else seq_len(j)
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
  vine_leading <- if (use_vine) max(1L, length(identity)) else 1L
  cpc_i <- cpc_j <- integer()
  cpc_names <- character()
  if (use_vine) {
    for (i in seq.int(vine_leading + 1L, p)) {
      for (j in seq_len(i - 1L)) {
        cpc_i <- c(cpc_i, as.integer(i - 1L))
        cpc_j <- c(cpc_j, as.integer(j - 1L))
        cpc_names <- c(cpc_names, paste0("cpc", i, "x", j))
      }
    }
  }
  native_plan <- list(
    structure = as.integer(native_structure),
    p = as.integer(p),
    q = as.integer(q),
    leading = as.integer(vine_leading),
    heterogeneous = isTRUE(heterogeneous),
    use_vine = isTRUE(use_vine),
    variance_multiplier = as.numeric(variance_multiplier),
    sd_index = as.integer(sd_index - 1L),
    vine_order = as.integer(vine_order - 1L),
    car_index = if (structure == "car") as.numeric(index) else numeric(0),
    pair_i = as.integer(pairs[, 1L] - 1L),
    pair_j = as.integer(pairs[, 2L] - 1L),
    share_names = share_names,
    cor_name = if (is.null(scalar)) "" else scalar,
    cpc_i = cpc_i,
    cpc_j = cpc_j,
    cpc_names = cpc_names
  )
  bt_record("bt_covariance",list(laws=laws,kernels=kernels,expressions=expressions,Z=Z,pairs=pairs,design=design,
    multipliers=multipliers, variance_multiplier=variance_multiplier, allocation_name=allocation$name,
    sd_labels=sd_labels, sd_index=sd_index, units=units, vine_order=vine_order, lkj_eta=eta,
    correlation=corr, factor=L, labels=labels, type=structure, cor_id=scalar, native_plan=native_plan,
    cor_label=if (!is.null(scalar) && structure=="us") paste0("rho(",labels[1L],",",labels[2L],")") else "rho"))
}

# The Cholesky factor of a matrix with one correlation. It is finite for all
# correlations of the closed support. A continuous process needs sorted times.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' * `tests/testthat/test-maths-t3.R`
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' * `tests/testthat/test-maths-t3.R`
#'
#' @param program,plan Destination and resolved covariance plan.
#' @param prefix,label Coordinate prefix and optional gate label.
#' @param inclusion Probability of including all correlations together.
#' @return A matrix of node names with structural zeros.
#' @noRd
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
        leading = np$leading,
        heterogeneous = if (has_axis) FALSE else np$heterogeneous,
        use_vine = np$use_vine,
        variance_multiplier = np$variance_multiplier,
        sd_index = np$sd_index,
        vine_order = np$vine_order,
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
bt_covariance_code <- function(plan) {
  if (!inherits(plan,"bt_covariance")) .model_stop("Supply a covariance plan.")
  vapply(plan$expressions, function(x) paste(deparse(x,width.cutoff=500L,control="keepNA"),collapse=" "), "")
}
