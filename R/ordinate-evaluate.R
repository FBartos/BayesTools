#' @rdname ordinates
#' @order 2
bt_ordinate_plan <- function(x, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                             lower = -Inf, upper = Inf, inverse = NULL,
                             direct = FALSE, stratum = NULL,
                             normalization_chart = "tangent", proposal = TRUE) {
  if (!is.character(normalization_chart) || length(normalization_chart) != 1L ||
      !normalization_chart %in% c("tangent", "logistic")) {
    .ordinate_error("Unknown normalization chart.")
  }
  if (!is.null(inverse) && !is.function(inverse)) {
    .ordinate_error("A coordinate inverse must be a function.")
  }
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) == 0L || any(!is.finite(x))) {
    .ordinate_error("Invalid draw, chain or evaluation identities.")
  }
  n <- length(x)
  bounds <- function(y) {
    if (!is.numeric(y) || !is.null(dim(y)) || !length(y) %in% c(1L, n) || anyNA(y)) {
      .ordinate_error("Supply a scalar or one bound per draw.")
    }
    rep_len(y, n)
  }
  lower <- bounds(lower)
  upper <- bounds(upper)
  if (any(lower >= upper | x < lower | x > upper)) {
    .ordinate_error("Draws do not satisfy declared support.")
  }
  if (!is.logical(direct) || !is.null(dim(direct)) || !length(direct) %in% c(1L, n) || anyNA(direct)) {
    .ordinate_error("Invalid direct evaluation mask.")
  }
  direct <- rep_len(direct, n)
  if (!is.null(stratum) && (!is.null(dim(stratum)) || length(stratum) != n || anyNA(stratum))) {
    .ordinate_error("Invalid stratum vector.")
  }
  if (!is.logical(proposal) || !is.null(dim(proposal)) || !length(proposal) %in% c(1L, n) || anyNA(proposal)) {
    .ordinate_error("Invalid mask of the draws with a proposal.")
  }
  proposal <- rep_len(proposal, n)
  if (any(direct) && !is.function(inverse)) {
    .ordinate_error("Direct ordinate rows require an inverse returning log_density.")
  }
  if (!is.null(gaussian)) {
    if (!is.matrix(gaussian) || !is.numeric(gaussian) || !all(dim(gaussian) == c(n, 2L))) {
      .ordinate_error("Provide two Gaussian columns, mean and SD, per draw.")
    }
    exact <- !is.na(gaussian[, 1L])
    if (any(is.nan(gaussian)) || any(exact != !is.na(gaussian[, 2L])) ||
        any(!is.finite(gaussian[exact, ])) || any(gaussian[exact, 2L] <= 0)) {
      .ordinate_error("Missing or invalid conditional row law.")
    }
  } else {
    exact <- rep(FALSE, n)
  }
  if (any(!direct & !exact) && !is.function(log_kernel)) {
    .ordinate_error("Missing or invalid conditional row law.")
  }
  if (!is.null(nuisance)) {
    if (!is.matrix(nuisance) || !is.numeric(nuisance) || nrow(nuisance) != n ||
        any(!is.finite(nuisance))) {
      .ordinate_error("Invalid nuisance matrix.")
    }
  }
  structure(
    list(
      x = as.numeric(x),
      log_kernel = log_kernel,
      gaussian = gaussian,
      nuisance = nuisance,
      lower = lower,
      upper = upper,
      inverse = inverse,
      direct = direct,
      stratum = stratum,
      normalization_chart = normalization_chart,
      proposal = proposal
    ),
    class = "bt_ordinate_plan"
  )
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Continuous posterior density from conditional rows
#'
#' Evaluates a scalar density by qCMDE or IWMDE. A plan from
#' `bt_ordinate_plan()` can also supply normalized densities directly.
#'
#' @section Model and estimand of the continuous posterior ordinate:
#' Given data \eqn{y} and the selected event \eqn{E}, let \eqn{A} denote
#' the continuous branch with mass \eqn{m=P(A\mid y,E)}. On this branch
#' the joint posterior of focal coordinate \eqn{X} and remaining state
#' \eqn{U} is proportional to likelihood times prior, with conditional
#' kernel \eqn{q_u(x)} zero outside the row support. Write
#' \deqn{Z_u=\int q_u(x)\,dx,\qquad 0<Z_u<\infty,\qquad p_u(x)=q_u(x)/Z_u.}
#' For a one-to-one report \eqn{T=g_u(X)} with inverse \eqn{h_u}, the target
#' at \eqn{t} is the continuous density in the selected population,
#' \deqn{f(t)=m\,\mathrm E[p_U(h_U(t))\,|h'_U(t)|\mid y,E,A].}
#' An impossible inverse contributes zero. Atoms retain their probability
#' but contribute no density. With only continuous rows supplied, \eqn{m=1}.
#'
#' @section Derivation:
#' 1. Use aligned posterior draws \eqn{(x_i,u_i)} on \eqn{A}. The row must
#'    retain the same nuisance state, branch and kernel constant at every
#'    replacement. `.ordinate_subset()` takes a reproducible prefix of
#'    a permutation seeded by `ids` and restores row order. If a `stratum` has
#'    fewer than 50 rows in it, add its next rows up to 50 or all of them, because
#'    the other rows do not show that a rare stratum is missing. Estimate \eqn{m}
#'    by the full fraction `mass` of active rows before this selection.
#' 2. qCMDE averages conditional densities. With \eqn{z_i=h_{u_i}(t)}
#'    and \eqn{J_i=|h'_{u_i}(t)|}, its contribution is
#'    \deqn{D_i=q_{u_i}(z_i)J_i/Z_{u_i}.}
#'    For an exact Gaussian kernel, `.log_normal_interval()` gives the log
#'    support mass by differencing Normal probabilities, reflecting right
#'    tails. Otherwise `.ordinate_integrate()` estimates \eqn{Z_i} for each
#'    row. An error \eqn{\widehat Z_i=Z_i(1+e_i)} changes that contribution
#'    by the factor \eqn{1/(1+e_i)}.
#' 3. IWMDE replaces the reciprocal mass by a density ratio. For a fixed
#'    working density \eqn{w_u} of integral one supported where \eqn{q_u>0},
#'    \deqn{\mathrm E\left[\frac{w_u(X)}{q_u(X)}\mid u,y,E,A\right]=\frac{1}{Z_u}\int_{\{x:q_u(x)>0\}}w_u(x)\,dx=\frac1{Z_u}.}
#'    The code sets `adjustment` to log proposal minus log sampled kernel, giving
#'    \deqn{D_i=q_{u_i}(z_i)J_i\,w_{u_i}(x_i)/q_{u_i}(x_i).}
#'    The proposal uses the bounds alone to describe support, so mass
#'    in an interior gap reduces the expected contribution proportionally.
#'    The conditional second moment is the squared qCMDE contribution
#'    times \eqn{\int w_u^2/p_u}. Poor overlap can make it infinite.
#'    `.chen_weight()` fits on all non-direct draws, including the ones
#'    evaluated. The fixed-proposal identity gives no finite-sample
#'    unbiasedness guarantee for this fit. Its uncertainty is omitted.
#'    Without a fitted proposal, because of `proposal` or in a small stratum, use
#'    the conditional density itself, \eqn{w_u=q_u/Z_u}, which gives step 2
#'    and the smallest variance.
#' 4. The `direct` mask skips normalization and proposal fitting. At a
#'    finite log Jacobian, a nonmissing `log_density` from `inverse` gives
#'    \eqn{\log D_i} on the reported scale even for unmarked rows, and is
#'    required for marked rows. For other feasible inverses add the log
#'    Jacobian once to the log kernel plus the adjustment. The inverse
#'    may supply the log kernel at \eqn{z_i}.
#'    With \eqn{b=\max_i\log D_i} (`peak`) and \eqn{v_i=D_i e^{-b}}
#'    (`scaled`), average all selected rows:
#'    \deqn{\log\widehat f(t)=\log\widehat m+b+\log\bar v.}
#'    All zero terms give zero density and undefined relative precision.
#'    If stratum \eqn{g} has \eqn{N_g} of the \eqn{n} active rows and \eqn{k_g} of the
#'    \eqn{k} selected ones, multiply its \eqn{D_i} by \eqn{(N_g/k_g)(k/n)}
#'    (`row_weight`). The average is then \eqn{\sum_g(N_g/n)\bar D_g}, the
#'    stratified estimate of the average of all rows.
#' 5. Pool scales within `stratum`. Initially integrate the whole support
#'    unless gaps or peaks suggest cuts. Only this partitioned pass
#'    retries finite pieces on log distance to an end. The error must be
#'    nonfinite or at least 0.005 and the support boundary within 0.05
#'    piece widths. Bisect if both ends qualify. For each such interval
#'    \eqn{(a,b)} use \eqn{v>0} and
#'    \deqn{x=a+(b-a)e^{-v}\quad\text{or}\quad x=b-(b-a)e^{-v},\qquad |dx/dv|=(b-a)e^{-v}.}
#'    Sum masses and weight errors by mass share, flagging pieces with
#'    share at least 0.01 and error at least 0.05. Further retries can
#'    widen the scale or separate the peak from its tails. Compare masses
#'    to guard against losing a resolved peak.
#' 6. Near a nonzero finite endpoint let \eqn{d} be distance to it and
#'    \eqn{\delta} half the inward floating-point spacing. If
#'    \eqn{q(d)\approx C d^{\alpha-1}}, the slope of
#'    \eqn{\log[dq(d)]} against \eqn{\log d} estimates \eqn{\alpha}.
#'    `probe_ulp_side` estimates unresolved mass as
#'    \deqn{\int_0^\delta C v^{\alpha-1}dv=\frac{d q(d)}{\alpha}(\delta/d)^\alpha.}
#'    This increases the error diagnostic only. A narrow unseen mode
#'    or several powers at one end can defeat these checks.
#' 7. qCMDE is the default when row masses can be resolved. IWMDE can
#'    use reliable kernel ratios with a well matched proposal. It still
#'    computes masses to check, over the selected rows with a fitted proposal
#'    and with the weights of step 4,
#'    \deqn{\left|\operatorname{mean}_i[w_{u_i}(x_i)\widehat Z_i/q_{u_i}(x_i)]-1\right|.}
#'    This diagnostic never rescales the estimate. qCMDE checks the
#'    largest row error, and so does IWMDE for its rows without a fitted
#'    proposal, taking the larger of both checks. Both methods report the largest quadrature
#'    discrepancy and raise both diagnostics to at least the largest
#'    `quadrature_error` from `inverse`.
#'    For a supported reduced regression, `bt_gaussian_ordinate()` can
#'    integrate coefficients and sum gate states within each draw.
#' 8. `.ordinate_precision()` uses \eqn{v_i} and the original chain labels.
#'    With all active rows, insert zeros for inactive draws to include
#'    covariance with the mass estimate. With a subset, the first-order
#'    relative error of a product is a sum, so add the two relative
#'    standard errors as a conservative bound. Variances scale by
#'    \eqn{e^{2b}} for the full sequence or \eqn{(\widehat m e^b)^2}
#'    for selected active rows. For \eqn{k} of \eqn{n} active draws,
#'    sampling without replacement contributes the separate diagnostic
#'    \deqn{\sqrt{(1-k/n)s_v^2/k}/\bar v.}
#'    With strata it is the root of \eqn{\sum_gN_g^2(1-k_g/N_g)s_g^2/k_g}
#'    relative to \eqn{\sum_gN_g\bar v_g}. The frequencies of the strata vary along the
#'    whole chains. So apply `.ordinate_precision()` to a sequence of all
#'    rows (`sequence`) with the mean of its stratum in each row, plus
#'    \eqn{N_g/k_g} times the deviation in the selected rows. Its effective
#'    size cannot exceed \eqn{k}.
#'    The largest share is \eqn{\max v_i/\sum v_i}.
#'
#' @section What must not change:
#' * Normalize kernels on the original support. Keep zero contributions
#'   in the average and the same rows at every evaluation point.
#' * `exact` requires Gaussian normalization for every selected row and
#'   no use of a direct density. It does not certify the posterior average.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/conditional-ordinates.wl`
#' * `tests/testthat/test-maths-draws.R`
#' * `tests/testthat/test-phase-ab-contracts.R`
#'
#' @param x Focal draws or a plan.
#' @param at Reported coordinates.
#' @param log_kernel Paired row and candidate log kernels.
#' @param gaussian Exact means and SDs before truncation, or missing pairs.
#' @param nuisance Invariant predictors of the proposal.
#' @param lower,upper Row support.
#' @param chain,ids Chain labels and distinct source identities.
#' @param method,control Estimator and settings from `bt_density_control()`.
#' @param population Full chain labels and active mask.
#' @param inverse Map to the original coordinate and log absolute derivative.
#' @param normalization_chart Tangent or logistic integration chart.
#' @param direct Mask of rows with supplied normalized log densities.
#' @param stratum Labels for selecting rows, pooling scales and fitting proposals.
#' @param proposal Mask of rows for which IWMDE fits a proposal.
#' @return Densities, logs, selected identities, mass, precision and integration diagnostics.
#' @name bt_ordinate
#' @noRd
NULL

#' Evaluate a conditional mixture ordinate or a prior contrast
#'
#' Specify one conditional kernel per joint posterior draw. Conditional density
#' estimation normalizes each kernel separately. Importance weighting evaluates
#' a fitted conditional proposal on the original draws and multiplies by a
#' joint density ratio. The prior contrast calculation uses declared laws and
#' gate probabilities.
#'
#' @param x Focal values from the continuous branch of the selected population,
#'   or a `bt_ordinate_plan` object passed to `bt_ordinate()`.
#' @param at Finite evaluation points. Use a single threshold for
#'   `bt_linear_probability()`. The law, linear density and effect
#'   probability functions accept vectors.
#' @param thresholds Strictly increasing finite numeric thresholds partitioning the scalar axis.
#' @param log_kernel Function of two paired vectors, row numbers in `x`
#'   and candidate values. Return one unnormalized conditional log density per pair.
#'   The nuisance state and normalization convention must stay fixed within each row.
#' @param gaussian Numeric matrix with a mean and standard deviation per row
#'   before support truncation. Use two missing entries for a row that needs
#'   `log_kernel`. Never pass an approximation as an exact Gaussian row.
#' @param nuisance Numeric matrix of conditioning coordinates invariant under focal replacement.
#'   Required only for conditional IWMDE weights. With no columns the proposal is marginal.
#' @param lower,upper Focal support limits, scalar or one value per draw.
#' @param chain,ids Finite numeric chain labels and distinct positive integer source row IDs.
#' @param method `"qCMDE"` or `"IWMDE"`.
#' @param control Named list of density controls. `samples` selects a fixed
#'   budget (500 for qCMDE, 1000 for IWMDE, or `Inf` for all draws).
#'   `normalization_points` and `normalization_prob` control quadrature
#'   resolution (defaults `NULL` for automatic and `0.999`).
#'   `target_relative_mcse` (0.05), `display_grid` (`"adaptive"` or
#'   `"uniform"`) and `n_points` (100) describe precision and display
#'   requests for callers. Finite counts must be integers of at least 20.
#'   Both probabilities must be positive and at most one. For qCMDE,
#'   `normalization_prob` must be less than one.
#' @param normalization_chart Use `"tangent"` for general integrands or
#'   `"logistic"` to map the full support of log-link slopes without
#'   exponentiating very large candidate values in the outer panels.
#' @param direct Logical scalar or per-draw mask indicating rows whose
#'   `inverse` must supply normalized `log_density` directly, bypassing
#'   row-kernel normalization and IWMDE proposal weighting. A `log_density` that is
#'   not missing also replaces the kernel in other rows.
#' @param stratum Optional per-draw stratum identifier vector used to group
#'   disjoint branch scales during numerical normalization and IWMDE proposal fitting.
#'   At least 50 rows of each stratum are used, or all of its rows, also if
#'   `samples` is smaller, and every stratum has its share of all rows as weight.
#'   If the rows that are not `direct` have several strata, IWMDE uses the
#'   normalized conditional density, as in qCMDE, for the rows of a stratum and
#'   kind of support with fewer than 50 distinct values, because a proposal from
#'   so few values is not reliable.
#' @param proposal Logical scalar or per-draw mask. `FALSE` indicates rows for which
#'   IWMDE uses the normalized conditional density, as in qCMDE, in place of a
#'   fitted proposal, because no simple proposal follows it.
#' @param inverse Optional function of row indices and evaluation values for
#'   a conditional, one-to-one transformation. Return a list of the corresponding
#'   original coordinates (`value`) and log absolute inverse derivative
#'   (`log_jacobian`). Use negative infinity outside the conditional support.
#'   An optional `log_density` is the normalized log density at the evaluation
#'   values, including the Jacobian, or `NA` for rows that use the kernel.
#'   Normalization and proposal fitting stay on the original coordinates.
#' @param population For a mixed distribution, a list with `chain` and
#'   `active` (a logical mask) for the full selected population. Active rows
#'   must correspond to `x` in order.
#' @param law A scalar prior declaration.
#' @param scale,offset The multiplier and constant of an affine transformation.
#' @param model A compiled model declaration.
#' @param weights Named coefficients of a linear contrast.
#' @param conditional Restrict the prior to the inclusion event.
#' @param tails Set to `FALSE` if only the density is needed. The probabilities of
#'   coordinates of a [bt_total_budget()] are then missing, which saves time.
#' @param event Names of groups. A conditional prior then includes at least one of
#'   them. By default use contributing groups after combining aliases.
#'   An ungated constant alone does not open the event.
#' @param nodes Integer of at least four. The multiplier integral starts
#'   with 18 probability panels, splits at zero when needed and refines
#'   panels by comparing this rule with a half-size rule.
#' @param separate_atoms Logical flag. When `TRUE`, return continuous cell
#'   probabilities and discrete point-mass states separately.
#' @param eval_weights Optional list of named weight vectors evaluated at each
#'   separated discrete atom using the same compensated projection arithmetic as
#'   `bt_project()`. Each contrast must be deterministic at every separated
#'   reference atom; otherwise a classed `bt_ordinate_error` is raised.
#'
#' @details
#' Numerical rows use a tangent transformation of the full support by default, or
#' a logistic transformation when requested, and composite Gauss-Kronrod
#' quadrature with an embedded Gauss rule. Concentration
#' cuts are located from observed draws and local kernel probes, so an isolated
#' narrow mode that is sparsely visited in the active subset or missed by
#' quadrature probes may escape the normalization diagnostic; supply
#' `stratum` when discrete nuisance states have distinct conditional supports
#' or narrow peak locations. Finite boundary pieces use a log-boundary change of
#' variables for integrable algebraic endpoint singularities, and nonzero finite
#' endpoints use a leading power-law check to flag material mass inside the
#' unrepresentable half-ULP boundary neighborhood; multi-component singular
#' mixtures concentrating material mass inside a single floating-point ULP of a
#' nonzero endpoint are outside standard double-precision quadrature (reparameterize
#' or shift the singular endpoint to zero). An exact
#' Gaussian row uses its Normal interval mass. IWMDE fits Gaussian working
#' weights, a logit chart for finite intervals and a compact positive-distance
#' proposal for a single finite boundary. Its normalization diagnostic is
#' computed separately and does not rescale the estimate.
#'
#' Monte Carlo standard errors use within-chain batches and a lower bound
#' from the dispersion of chain means. The effective count uses the
#' batch-adjusted Kish count, capped separately by the variance of a
#' contribution divided by the between-chain variance estimate for the mean.
#' The errors omit the
#' uncertainty of estimating a proposal. If only some active rows of a mixed
#' population are selected, the reported relative error adds the active-mass
#' and active-branch relative errors as a conservative bound. The separate
#' finite-population subsampling error is not added a second time.
#'
#' @returns `bt_density_control()` returns validated settings.
#' `bt_ordinate_plan()` returns a validated `bt_ordinate_plan` object.
#' `bt_linear_coordinates()` returns weights on scalar coordinates,
#' their prior and null laws, groups and ordered unit declarations. Ordered
#' totals and fixed shares reduce exactly. A remaining random allocation
#' prevents this reduction. The probability, density and partition
#' functions have a separate calculation for ordered contrasts. If a
#' single ordered unit still needs random shares of several factors,
#' they raise `BayesTools_linear_target_unavailable`. Test its total,
#' specify fixed fractions or simulate jointly with [bt_prior_draws()].
#'
#' An untruncated inverse-chi scale shared by a ridge group gives a
#' joint Student law. For [prior_g()], scalar reduction requires a
#' single coefficient from the group, no other gated term in that
#' group and a fixed `g` or an untruncated inverse gamma prior on `g`.
#' Two independent non-Gaussian coordinates are integrated by
#' numerical convolution.
#' `bt_law_probability()` accepts one or several thresholds for a single law. It, `bt_linear_probability()`, and vectorized `bt_linear_density()` return continuous density, probability below
#' and above the threshold, and the discrete probability at the threshold. Integrals over the allocations of several
#' ordered factors are numerical, and add the `error` of the density and the `tail_error` of the probabilities. The `error` is
#' infinite where the density jumps, as at the end of its values.
#' `bt_effect_probability()` returns the same for the effects of coefficients whose
#' priors have a `multiply_by` attribute, averaged over the prior of one common multiplying
#' parameter, which can be a part of the contrast as well. The density is missing where it can be infinite, such as
#' that at zero of an effect in units of an SD with a half-Normal prior. The other functions describe the coefficients before the multiplication.
#' `bt_linear_partition()` returns the `2 * length(thresholds) + 1` disjoint interval and point-atom probabilities computed within each atomic component before applying mixture weights, or a list with `continuous` and `atoms` when `separate_atoms = TRUE`.
#' The probability lists use `density`, strict tails `below` and `above`,
#' and `atom`. For a sum of beta prime variables with a singular density
#' at zero the boundary density can be unreliable. See [bt_law_end_asymp()].
#'
#' `bt_ordinate()` returns `values` and `log_values` in evaluation order.
#' With `population`, the density includes the fraction `active_mass` of
#' selected rows in the continuous branch. Without it, that mass is one.
#' When `samples` is smaller than the number of active rows, a reproducible
#' subset is selected without replacement using the source IDs. The result
#' includes these `ids`, `relative_mcse`, `ess`, `max_weight_share`,
#' mass, estimated precision and integration diagnostics. Clients must inspect
#' the numerical and precision diagnostics before using an estimate.
#'
#' @examples
#' x <- qnorm((seq_len(200) - 0.5) / 200)
#' r <- bt_ordinate(x, c(-1, 0, 1), gaussian = cbind(rep(0, 200), 1))
#' r$values
#' @aliases ordinates
#' @rdname ordinates
#' @order 1
bt_ordinate <- function(x, at, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                        lower = -Inf, upper = Inf, chain = rep(1L, length(x)),
                        ids = seq_along(x), method = "qCMDE", control = NULL,
                        population = NULL, inverse = NULL, normalization_chart = "tangent",
                        direct = FALSE, stratum = NULL) {
  proposal <- TRUE
  if (inherits(x, "bt_ordinate_plan")) {
    if (!missing(log_kernel) || !missing(gaussian) || !missing(nuisance) ||
        !missing(lower) || !missing(upper) || !missing(inverse) ||
        !missing(normalization_chart) || !missing(direct) || !missing(stratum)) {
      .ordinate_error("Do not supply plan fields separately when passing a bt_ordinate_plan.")
    }
    plan <- x
    x <- plan$x
    log_kernel <- plan$log_kernel
    gaussian <- plan$gaussian
    nuisance <- plan$nuisance
    lower <- plan$lower
    upper <- plan$upper
    inverse <- plan$inverse
    direct <- plan$direct
    stratum <- plan$stratum
    normalization_chart <- plan$normalization_chart
    proposal <- plan$proposal
  }
  control <- bt_density_control(method, control)
  plan <- bt_ordinate_plan(
    x = x, log_kernel = log_kernel, gaussian = gaussian, nuisance = nuisance,
    lower = lower, upper = upper, inverse = inverse, direct = direct,
    stratum = stratum, normalization_chart = normalization_chart, proposal = proposal
  )
  x <- plan$x
  log_kernel <- plan$log_kernel
  gaussian <- plan$gaussian
  nuisance <- plan$nuisance
  lower <- plan$lower
  upper <- plan$upper
  proposal <- plan$proposal
  # Rows without a proposal need the masses of qCMDE.
  rule <- if (all(proposal)) method else "qCMDE"
  inverse <- plan$inverse
  direct_mask <- plan$direct
  stratum <- plan$stratum
  normalization_chart <- plan$normalization_chart
  n <- length(x)
  vector <- function(v) is.numeric(v) && is.null(dim(v)) && length(v) > 0L && all(is.finite(v))
  if (!vector(at) || !vector(ids) || length(ids) != n ||
      anyDuplicated(ids) || any(ids != floor(ids)) || any(ids < 1) ||
      !vector(chain) || length(chain) != n) .ordinate_error("Invalid draw, chain or evaluation identities.")
  if (is.null(gaussian)) gaussian <- matrix(NA_real_, n, 2L)
  exact <- !is.na(gaussian[, 1L])
  if (is.null(nuisance)) nuisance <- matrix(numeric(), n, 0L)
  kernel <- function(row, value) {
    if (length(row) != length(value) || any(!is.finite(value))) .ordinate_error("Invalid candidate rows.")
    out <- rep(-Inf, length(value))
    ok <- value >= lower[row] & value <= upper[row]
    normal <- ok & exact[row]
    r <- row[normal]
    out[normal] <- stats::dnorm(value[normal], gaussian[r, 1L], gaussian[r, 2L], log = TRUE)
    other <- ok & !normal
    if (any(other)) {
      y <- log_kernel(row[other], value[other])
      if (!is.numeric(y) || length(y) != sum(other) || anyNA(y) || any(y == Inf)) {
        .ordinate_error("The model returned invalid log ordinates.")
      }
      out[other] <- y
    }
    out
  }
  all_direct <- all(direct_mask)
  rows <- .ordinate_subset(ids, control$samples, stratum)
  size <- length(rows)
  # Rows represent their stratum with its share of all rows.
  group <- if (is.null(stratum)) rep(1L, n) else match(stratum, unique(stratum))
  total_rows <- tabulate(group)
  used_rows <- tabulate(group[rows], length(total_rows))
  row_weight <- (total_rows / used_rows * size / n)[group[rows]]
  dr_sel <- direct_mask[rows]
  log_mass <- error <- numeric(size)
  closed <- (!dr_sel) & exact[rows]
  if (any(closed)) {
    r <- rows[closed]
    log_mass[closed] <- .log_normal_interval(lower[r], upper[r], gaussian[r, 1L], gaussian[r, 2L])
  }
  points <- 0L
  need_int <- (!dr_sel) & (!closed)
  if (any(need_int)) {
    r_all <- rows[need_int]
    st_r <- if (is.null(stratum)) rep(1L, length(r_all)) else stratum[r_all]
    lm_all <- err_all <- numeric(length(r_all))
    for (st_val in unique(st_r)) {
      loc_idx <- which(st_r == st_val)
      r <- r_all[loc_idx]
      x_pool <- if (is.null(stratum)) x[!direct_mask] else x[!direct_mask & stratum == st_val]
      scale <- stats::sd(x_pool)
      # A stratum of a single value has the scale of all draws.
      if (!is.null(stratum) && !isTRUE(scale > 0)) scale <- stats::sd(x[!direct_mask])
      if (!is.finite(scale) || scale <= 0) .ordinate_error("Continuous target has no usable spread.")
      # Detect separated concentrations (recursive local-scale gaps) and sharp
      # embedded modes via a direct vectorized kernel scan across segment draws
      # on both sorted-x global rows (row-order invariant; catches 1-draw shared
      # spikes) and local x-nearest rows (catches row-dependent conditional
      # mixtures whose narrow weight concentrates on local rows).
      cluster_cuts <- numeric(0)
      if (length(x_pool) >= 6L) {
        xs <- sort(x_pool)
        n_xs <- length(xs)
        min_side <- max(3L, as.integer(floor(0.005 * n_xs)))
        r_ord <- r[order(x[r], ids[r])]
        x_r_ord <- x[r_ord]
        nr_ord <- length(r_ord)
        r_glob <- r_ord[unique(round(seq(1, nr_ord, length.out = min(5L, nr_ord))))]
        nr_glob <- length(r_glob)
        k_loc <- min(3L, nr_ord)
        min_lo <- min(lower[r])
        max_hi <- max(upper[r])
        local_rows_mat <- function(z_pts) {
          pos <- findInterval(z_pts, x_r_ord)
          s_idx <- pmax(1L, pmin(nr_ord - k_loc + 1L, pos - as.integer(floor((k_loc - 1L) / 2L))))
          matrix(r_ord[outer(seq_len(k_loc) - 1L, s_idx, "+")], nrow = k_loc, ncol = length(z_pts))
        }
        eval_drops <- function(z_pts, d_val, seg_lo, seg_hi, row_mat, h0_mat = NULL) {
          nr_m <- nrow(row_mat)
          nz <- length(z_pts)
          rows_rep <- as.integer(row_mat)
          z_rep <- rep(z_pts, each = nr_m)
          lo_rep <- lower[rows_rep]
          hi_rep <- upper[rows_rep]
          if (is.null(h0_mat)) {
            ok0 <- z_rep > lo_rep & z_rep < hi_rep
            h0_vec <- rep(NA_real_, length(z_rep))
            if (any(ok0)) h0_vec[ok0] <- kernel(rows_rep[ok0], z_rep[ok0])
            h0_mat <- matrix(h0_vec, nrow = nr_m, ncol = nz)
          }
          int_l <- is.finite(seg_lo) & seg_lo > lo_rep
          int_r <- is.finite(seg_hi) & seg_hi < hi_rep
          zl <- ifelse(int_l, pmax(seg_lo, z_rep - d_val), z_rep - d_val)
          zr <- ifelse(int_r, pmin(seg_hi, z_rep + d_val), z_rep + d_val)
          in_l <- ifelse(int_l, zl < z_rep, zl > lo_rep) & zl < hi_rep
          in_r <- ifelse(int_r, zr > z_rep, zr < hi_rep) & zr > lo_rep
          hl <- rep(NA_real_, length(z_rep))
          hr <- rep(NA_real_, length(z_rep))
          if (any(in_l)) hl[in_l] <- kernel(rows_rep[in_l], zl[in_l])
          if (any(in_r)) hr[in_r] <- kernel(rows_rep[in_r], zr[in_r])
          h0_vec <- as.numeric(h0_mat)
          dl <- ifelse(in_l & is.finite(h0_vec) & is.finite(hl), h0_vec - hl, NA_real_)
          dr <- ifelse(in_r & is.finite(h0_vec) & is.finite(hr), h0_vec - hr, NA_real_)
          two_sided <- (in_l | int_l) & (in_r | int_r)
          dv <- ifelse(two_sided, pmin(dl, dr), ifelse(in_l, dl, dr))
          d_mat <- matrix(dv, nrow = nr_m, ncol = nz)
          meds <- apply(d_mat, 2L, function(col) {
            fin <- col[is.finite(col)]
            if (!length(fin)) NA_real_ else stats::median(fin)
          })
          list(med = meds, h0 = h0_mat)
        }
        segs <- list(list(i1 = 1L, i2 = n_xs, lo = -Inf, hi = Inf))
        cuts_acc <- numeric(0)
        for (depth in 1:6) {
          next_segs <- list()
          split_any <- FALSE
          for (sg in segs) {
            i1 <- sg$i1
            i2 <- sg$i2
            m_sg <- i2 - i1 + 1L
            if (m_sg < 2L || length(cuts_acc) >= 14L) {
              next_segs[[length(next_segs) + 1L]] <- sg
              next
            }
            x_sg <- xs[i1:i2]
            sd_sg <- stats::sd(x_sg)
            if (!is.finite(sd_sg) || sd_sg <= 0) {
              next_segs[[length(next_segs) + 1L]] <- sg
              next
            }
            kept <- integer(0)
            if (m_sg >= 2L * min_side) {
              gaps <- diff(x_sg)
              cand_g <- which(gaps > max(0.5, 4.5 / sqrt(m_sg)) * sd_sg)
              prev_end <- 0L
              for (g in cand_g) {
                if ((g - prev_end) >= min_side && (m_sg - g) >= min_side) {
                  kept <- c(kept, g)
                  prev_end <- g
                  if (length(cuts_acc) + length(kept) >= 14L) break
                }
              }
            }
            if (length(kept)) {
              split_any <- TRUE
              cut_pts <- 0.5 * (x_sg[kept] + x_sg[kept + 1L])
              cuts_acc <- c(cuts_acc, cut_pts)
              starts <- c(1L, kept + 1L)
              ends <- c(kept, m_sg)
              b_edges <- c(sg$lo, cut_pts, sg$hi)
              for (k in seq_along(starts)) {
                next_segs[[length(next_segs) + 1L]] <- list(
                  i1 = i1 + starts[k] - 1L, i2 = i1 + ends[k] - 1L,
                  lo = b_edges[k], hi = b_edges[k + 1L]
                )
              }
              next
            }
            if (length(cuts_acc) <= 12L) {
              if (m_sg <= 500L) {
                z_cand <- unique(x_sg)
              } else {
                z_base <- x_sg[unique(round(seq(1, m_sg, length.out = 400L)))]
                x_r_seg <- unique(x_r_ord[x_r_ord >= x_sg[1L] & x_r_ord <= x_sg[m_sg]])
                if (length(x_r_seg) > 500L) {
                  x_r_seg <- x_r_seg[unique(round(seq(1, length(x_r_seg), length.out = 500L)))]
                }
                z_cand <- sort(unique(c(z_base, x_r_seg)))
              }
              if (length(z_cand) >= 2L) {
                nz_c <- length(z_cand)
                rm_glob <- matrix(r_glob, nrow = nr_glob, ncol = nz_c)
                sc1 <- eval_drops(z_cand, 0.015 * sd_sg, sg$lo, sg$hi, rm_glob)
                sc2 <- eval_drops(z_cand, 0.12 * sd_sg, sg$lo, sg$hi, rm_glob, h0_mat = sc1$h0)
                glob_med <- ifelse(
                  is.finite(sc1$med) & is.finite(sc2$med), pmax(sc1$med, sc2$med),
                  ifelse(is.finite(sc1$med), sc1$med, sc2$med)
                )
                hits_glob <- which(is.finite(glob_med) & glob_med > 1.5)
                j_best <- NA_integer_
                if (length(hits_glob)) {
                  j_best <- hits_glob[which.max(glob_med[hits_glob])]
                  z_peak <- z_cand[j_best]
                  r_peak <- r_glob
                  h0_peak <- sc1$h0[, j_best, drop = FALSE]
                } else {
                  rm_loc <- local_rows_mat(z_cand)
                  sl1 <- eval_drops(z_cand, 0.015 * sd_sg, sg$lo, sg$hi, rm_loc)
                  sl2 <- eval_drops(z_cand, 0.04 * sd_sg, sg$lo, sg$hi, rm_loc, h0_mat = sl1$h0)
                  loc_med <- ifelse(
                    is.finite(sl1$med) & is.finite(sl2$med), pmax(sl1$med, sl2$med),
                    ifelse(is.finite(sl1$med), sl1$med, sl2$med)
                  )
                  hits_loc <- which(is.finite(loc_med) & loc_med > 1.5)
                  if (length(hits_loc)) {
                    j_best <- hits_loc[which.max(loc_med[hits_loc])]
                    z_peak <- z_cand[j_best]
                    r_peak <- rm_loc[, j_best]
                    h0_peak <- sl1$h0[, j_best, drop = FALSE]
                  }
                }
                if (!is.na(j_best)) {
                  rm_peak <- matrix(r_peak, nrow = length(r_peak), ncol = 1L)
                  lo_p <- lower[r_peak]
                  hi_p <- upper[r_peak]
                  int_l_p <- is.finite(sg$lo) & sg$lo > lo_p
                  int_r_p <- is.finite(sg$hi) & sg$hi < hi_p
                  near_outer <- any((!int_l_p & (z_peak - 0.001 * sd_sg) < lo_p) |
                                    (!int_r_p & (z_peak + 0.001 * sd_sg) > hi_p))
                  d_fine <- (if (near_outer) c(0.001, 0.003, 0.01, 0.03, 0.09, 0.15)
                             else c(0.0003, 0.001, 0.003, 0.01, 0.03, 0.09, 0.15)) * sd_sg
                  d_hit <- NA_real_
                  for (d_f in d_fine) {
                    dr_f <- eval_drops(z_peak, d_f, sg$lo, sg$hi, rm_peak, h0_mat = h0_peak)$med
                    if (is.finite(dr_f) && dr_f > 1.5) {
                      d_hit <- d_f
                      break
                    }
                  }
                  if (is.finite(d_hit)) {
                    pad <- 4 * d_hit
                    c_lo <- z_peak - pad
                    c_hi <- z_peak + pad
                    b_min <- 1e-4 * scale
                    local_cuts <- numeric(0)
                    if (c_lo > min_lo && c_lo > sg$lo &&
                        (!is.finite(min_lo) || (c_lo - min_lo) > b_min) &&
                        (!is.finite(max_hi) || (max_hi - c_lo) > b_min)) {
                      local_cuts <- c(local_cuts, c_lo)
                    }
                    if (c_hi < max_hi && c_hi < sg$hi &&
                        (!is.finite(max_hi) || (max_hi - c_hi) > b_min) &&
                        (!is.finite(min_lo) || (c_hi - min_lo) > b_min)) {
                      local_cuts <- c(local_cuts, c_hi)
                    }
                    if (length(local_cuts)) {
                      cuts_acc <- c(cuts_acc, local_cuts)
                      split_any <- TRUE
                      b_edges <- c(sg$lo, local_cuts, sg$hi)
                      for (k in seq_len(length(b_edges) - 1L)) {
                        in_k <- which(x_sg >= b_edges[k] & (if (k < length(b_edges) - 1L) x_sg < b_edges[k + 1L] else x_sg <= b_edges[k + 1L]))
                        if (length(in_k)) {
                          next_segs[[length(next_segs) + 1L]] <- list(
                            i1 = i1 + in_k[1L] - 1L, i2 = i1 + in_k[length(in_k)] - 1L,
                            lo = b_edges[k], hi = b_edges[k + 1L]
                          )
                        }
                      }
                      next
                    }
                  }
                }
              }
            }
            next_segs[[length(next_segs) + 1L]] <- sg
          }
          segs <- next_segs
          if (!split_any) break
        }
        if (length(cuts_acc)) {
          cluster_cuts <- sort(unique(cuts_acc))
        }
      }
      # Log-boundary substitution x = a + (b - a) * exp(-t) (or b - (b - a) * exp(-t))
      # turns integrable algebraic endpoint singularities (e.g. Gamma(shape < 1), Beta)
      # into smooth exponentially decaying integrands on t in (0, Inf).
      integrate_log_boundary <- function(r_idx, lo_v, hi_v, side_left) {
        w_v <- hi_v - lo_v
        lw_v <- log(w_v)
        lk_t <- if (side_left) {
          function(loc_i, t) {
            xv <- lo_v[loc_i] + w_v[loc_i] * exp(-t)
            ok <- is.finite(xv) & xv > lo_v[loc_i] & xv < hi_v[loc_i]
            out <- rep(-Inf, length(t))
            if (any(ok)) out[ok] <- kernel(r_idx[loc_i[ok]], xv[ok]) + lw_v[loc_i[ok]] - t[ok]
            out
          }
        } else {
          function(loc_i, t) {
            xv <- hi_v[loc_i] - w_v[loc_i] * exp(-t)
            ok <- is.finite(xv) & xv > lo_v[loc_i] & xv < hi_v[loc_i]
            out <- rep(-Inf, length(t))
            if (any(ok)) out[ok] <- kernel(r_idx[loc_i[ok]], xv[ok]) + lw_v[loc_i[ok]] - t[ok]
            out
          }
        }
        m_sub <- length(r_idx)
        .ordinate_integrate(
          lk_t, seq_len(m_sub), rep(0, m_sub), rep(4, m_sub),
          rep(0, m_sub), rep(Inf, m_sub), control, "tangent",
          method = rule, allow_zero = TRUE
        )
      }
      if (length(cluster_cuts)) {
        m_r <- length(r)
        edges <- c(-Inf, cluster_cuts, Inf)
        n_cl <- length(edges) - 1L
        lm_parts <- matrix(-Inf, m_r, n_cl)
        err_parts <- matrix(0, m_r, n_cl)
        for (cl in seq_len(n_cl)) {
          lo_cl <- pmax(lower[r], edges[cl])
          hi_cl <- pmin(upper[r], edges[cl + 1L])
          ok_cl <- which(hi_cl > lo_cl)
          if (!length(ok_cl)) next
          x_cl <- x_pool[x_pool >= edges[cl] & x_pool <= edges[cl + 1L]]
          w_cl <- if (is.finite(edges[cl]) && is.finite(edges[cl + 1L])) 0.2 * (edges[cl + 1L] - edges[cl]) else scale
          if (length(x_cl)) {
            c_cl <- stats::median(x_cl)
            sd_cl <- stats::sd(x_cl)
            s_cl <- if (is.finite(sd_cl) && sd_cl > 0) max(1e-8 * scale, sd_cl) else max(1e-8 * scale, min(scale, w_cl))
          } else {
            c_cl <- if (is.finite(edges[cl]) && is.finite(edges[cl + 1L])) {
              0.5 * (edges[cl] + edges[cl + 1L])
            } else if (is.finite(edges[cl])) {
              edges[cl]
            } else if (is.finite(edges[cl + 1L])) {
              edges[cl + 1L]
            } else {
              stats::median(x_pool)
            }
            s_cl <- max(1e-8 * scale, min(scale, w_cl))
          }
          res_cl <- .ordinate_integrate(
            kernel, r[ok_cl], rep(c_cl, length(ok_cl)), rep(s_cl, length(ok_cl)),
            lo_cl[ok_cl], hi_cl[ok_cl], control, normalization_chart,
            method = rule, allow_zero = TRUE
          )
          lm_cl <- res_cl$log_mass
          err_cl <- res_cl$error
          points <- max(points, res_cl$points)
          # Retry finite boundary and near-boundary pieces showing > 0.5% error with
          # a log-boundary change of variables to resolve integrable endpoint singularities.
          is_fin_b <- is.finite(lo_cl[ok_cl]) & is.finite(hi_cl[ok_cl])
          w_fin <- hi_cl[ok_cl] - lo_cl[ok_cl]
          is_lo_out <- is_fin_b & is.finite(lower[r[ok_cl]]) & ((lo_cl[ok_cl] - lower[r[ok_cl]]) <= 0.05 * w_fin)
          is_hi_out <- is_fin_b & is.finite(upper[r[ok_cl]]) & ((upper[r[ok_cl]] - hi_cl[ok_cl]) <= 0.05 * w_fin)
          need_lb <- which((!is.finite(err_cl) | err_cl >= 0.005) & (is_lo_out | is_hi_out))
          if (length(need_lb)) {
            lb_left <- need_lb[is_lo_out[need_lb] & !is_hi_out[need_lb]]
            lb_right <- need_lb[!is_lo_out[need_lb] & is_hi_out[need_lb]]
            lb_both <- need_lb[is_lo_out[need_lb] & is_hi_out[need_lb]]
            apply_lb <- function(loc_sub, res_lb) {
              points <<- max(points, res_lb$points)
              take <- is.finite(res_lb$error) & res_lb$error < err_cl[loc_sub] &
                (!is.finite(lm_cl[loc_sub]) | !is.finite(err_cl[loc_sub]) | res_lb$log_mass >= lm_cl[loc_sub] - 1e-4)
              if (any(take)) {
                lm_cl[loc_sub[take]] <<- res_lb$log_mass[take]
                err_cl[loc_sub[take]] <<- res_lb$error[take]
              }
            }
            if (length(lb_left)) {
              idx_l <- ok_cl[lb_left]
              apply_lb(lb_left, integrate_log_boundary(r[idx_l], lo_cl[idx_l], hi_cl[idx_l], TRUE))
            }
            if (length(lb_right)) {
              idx_r <- ok_cl[lb_right]
              apply_lb(lb_right, integrate_log_boundary(r[idx_r], lo_cl[idx_r], hi_cl[idx_r], FALSE))
            }
            if (length(lb_both)) {
              idx_b <- ok_cl[lb_both]
              mid_b <- 0.5 * (lo_cl[idx_b] + hi_cl[idx_b])
              r1 <- integrate_log_boundary(r[idx_b], lo_cl[idx_b], mid_b, TRUE)
              r2 <- integrate_log_boundary(r[idx_b], mid_b, hi_cl[idx_b], FALSE)
              top_b <- pmax(r1$log_mass, r2$log_mass)
              ok_b <- is.finite(top_b)
              w1 <- ifelse(ok_b & is.finite(r1$log_mass), exp(r1$log_mass - top_b), 0)
              w2 <- ifelse(ok_b & is.finite(r2$log_mass), exp(r2$log_mass - top_b), 0)
              wt_b <- w1 + w2
              lm_b <- ifelse(ok_b & wt_b > 0, top_b + log(wt_b), -Inf)
              err_b <- ifelse(ok_b & wt_b > 0, (w1 * r1$error + w2 * r2$error) / wt_b, Inf)
              apply_lb(lb_both, list(log_mass = lm_b, error = err_b, points = max(r1$points, r2$points)))
            }
          }
          # If a narrow empirical scale on a wide or semi-infinite piece still fails to
          # stabilize, retry only flagged rows at the wider interval/global scale; when
          # the initial pass had a finite error, reject mass drops exceeding 1e-4.
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          s_wide <- min(scale, w_cl)
          if (length(bad_cl) && s_cl < 0.25 * s_wide) {
            rb_idx <- ok_cl[bad_cl]
            res_w <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), rep(s_wide, length(rb_idx)),
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = rule, allow_zero = TRUE
            )
            points <- max(points, res_w$points)
            take <- is.finite(res_w$error) & res_w$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | !is.finite(err_cl[bad_cl]) | res_w$log_mass >= lm_cl[bad_cl] - 1e-4)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_w$log_mass[take]
              err_cl[bad_cl[take]] <- res_w$error[take]
            }
          }
          # Symmetric retry when heavy-tailed outliers inflate sd(x_cl) far above mad(x_cl).
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          mad_cl <- if (length(x_cl) >= 2L) stats::mad(x_cl) else NA_real_
          if (length(bad_cl) && is.finite(mad_cl) && mad_cl > 0 && mad_cl < 0.25 * s_cl) {
            rb_idx <- ok_cl[bad_cl]
            res_m <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), rep(max(1e-8 * scale, mad_cl), length(rb_idx)),
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = rule, allow_zero = TRUE
            )
            points <- max(points, res_m$points)
            take <- is.finite(res_m$error) & res_m$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | !is.finite(err_cl[bad_cl]) | res_m$log_mass >= lm_cl[bad_cl] - 1e-4)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_m$log_mass[take]
              err_cl[bad_cl[take]] <- res_m$error[take]
            }
          }
          # On semi-infinite outer pieces, rows with conditional spread far wider
          # than the stratum scale can under-resolve at scale; retry flagged rows
          # at a wider tail scale while blocking any material (> 1.6%) mass drop.
          bad_cl <- which(!is.finite(err_cl) | err_cl >= 0.025)
          if (length(bad_cl) && (is.infinite(edges[cl]) || is.infinite(edges[cl + 1L]))) {
            rb_idx <- ok_cl[bad_cl]
            s_tail <- pmax(abs(x[r[rb_idx]] - c_cl), 5 * max(s_cl, scale))
            res_tw <- .ordinate_integrate(
              kernel, r[rb_idx], rep(c_cl, length(rb_idx)), s_tail,
              lo_cl[rb_idx], hi_cl[rb_idx], control, normalization_chart,
              method = rule, allow_zero = TRUE
            )
            points <- max(points, res_tw$points)
            take <- is.finite(res_tw$error) & res_tw$error < err_cl[bad_cl] &
              (!is.finite(lm_cl[bad_cl]) | res_tw$log_mass >= lm_cl[bad_cl] - 0.016)
            if (any(take)) {
              lm_cl[bad_cl[take]] <- res_tw$log_mass[take]
              err_cl[bad_cl[take]] <- res_tw$error[take]
            }
          }
          lm_parts[ok_cl, cl] <- lm_cl
          err_parts[ok_cl, cl] <- err_cl
        }
        m_top <- apply(lm_parts, 1L, max)
        ok_top <- is.finite(m_top)
        w_mat <- matrix(0, m_r, n_cl)
        if (any(ok_top)) {
          fin_p <- is.finite(lm_parts) & ok_top
          w_mat[fin_p] <- exp(lm_parts[fin_p] - m_top[row(lm_parts)[fin_p]])
        }
        w_tot <- rowSums(w_mat)
        lm_r <- ifelse(ok_top & w_tot > 0, m_top + log(w_tot), NA_real_)
        err_r <- rep(Inf, m_r)
        ok_c <- is.finite(lm_r)
        if (any(ok_c)) {
          wt_c <- w_tot[ok_c]
          wm_c <- w_mat[ok_c, , drop = FALSE]
          em_c <- err_parts[ok_c, , drop = FALSE]
          # Only propagate Inf from pieces carrying > 1e-12 share of total mass,
          # and never let a >= 1% mass piece with >= 5% unresolved error hide below 0.025.
          err_c <- ifelse(wm_c > 1e-12 * wt_c, wm_c * em_c, wm_c)
          w_err <- rowSums(err_c) / wt_c
          big_bad <- ifelse(wm_c >= 0.01 * wt_c & (!is.finite(em_c) | em_c >= 0.05), em_c, 0)
          err_r[ok_c] <- pmax(w_err, apply(big_bad, 1L, max))
        }
        if (any(!is.finite(lm_r))) {
          # Fall back to standard global pass for any row that saw zero mass across clusters.
          miss <- which(!is.finite(lm_r))
          fb <- .ordinate_integrate(kernel, r[miss], x[r[miss]], rep(scale, length(miss)),
                                    lower[r[miss]], upper[r[miss]], control, normalization_chart, method = rule)
          lm_r[miss] <- fb$log_mass
          err_r[miss] <- fb$error
          points <- max(points, fb$points)
        }
      } else {
        normalized <- .ordinate_integrate(kernel, r, x[r], rep(scale, length(r)), lower[r], upper[r], control, normalization_chart, method = rule)
        lm_r <- normalized$log_mass
        err_r <- normalized$error
        points <- max(points, normalized$points)
      }
      # Tail draws far from the marginal bulk or near a sharp conditional peak
      # (e.g. tau | retained random effects near 0) can compress the peak into a
      # tiny fraction of the tangent/logistic chart; adaptively retry only flagged
      # rows while never shrinking the global chart alone (which can drop a
      # distant mode on a multimodal conditional density).
      init_lm_raw <- lm_r
      has_cuts <- length(cluster_cuts) > 0L
      bad <- which(!is.finite(err_r) | err_r >= 0.025)
      if (length(bad)) {
        med <- stats::median(x_pool)
        init_res <- is.finite(lm_r) & is.finite(err_r) & err_r < 0.25
        max_lm <- ifelse(init_res, lm_r, -Inf)
        max_lm_err <- ifelse(init_res, err_r, Inf)
        if (has_cuts && exists("lm_parts", inherits = FALSE)) {
          # Even if one minor cluster piece failed, the sum of already-resolved pieces
          # is a valid lower bound on the total mass so a global retry cannot drop modes.
          ok_piece <- is.finite(lm_parts) & is.finite(err_parts) & err_parts < 0.25
          has_ok <- rowSums(ok_piece) > 0L
          if (any(has_ok)) {
            lm_ok <- ifelse(ok_piece, lm_parts, -Inf)
            top_ok <- apply(lm_ok, 1L, max)
            w_ok <- matrix(0, nrow(lm_parts), ncol(lm_parts))
            fin_ok <- ok_piece & is.finite(top_ok)
            w_ok[fin_ok] <- exp(lm_ok[fin_ok] - top_ok[row(lm_ok)[fin_ok]])
            wt_ok <- rowSums(w_ok)
            lb_lm <- ifelse(has_ok & is.finite(top_ok) & wt_ok > 0, top_ok + log(wt_ok), -Inf)
            lb_err <- ifelse(has_ok & wt_ok > 0, rowSums(w_ok * ifelse(ok_piece, err_parts, 0)) / wt_ok, Inf)
            use_lb <- is.finite(lb_lm) & (!is.finite(max_lm) | lb_lm > max_lm)
            if (any(use_lb)) {
              max_lm[use_lb] <- lb_lm[use_lb]
              max_lm_err[use_lb] <- lb_err[use_lb]
            }
          }
        }
        sharp_at_x <- rep(FALSE, length(r))
        if (!has_cuts) {
          rb0 <- r[bad]
          xb0 <- x[rb0]
          lob0 <- lower[rb0]
          hib0 <- upper[rb0]
          d0 <- pmin(xb0 - lob0, hib0 - xb0)
          h0 <- pmin(0.05 * scale, ifelse(is.finite(d0) & d0 > 0, 0.25 * d0, 0.05 * scale))
          ok0 <- is.finite(h0) & h0 > 0 & (xb0 - h0 > lob0) & (xb0 + h0 < hib0)
          if (any(ok0)) {
            i0 <- which(ok0)
            r0 <- rb0[i0]; x0 <- xb0[i0]; hh0 <- h0[i0]
            fv0 <- tryCatch(kernel(c(r0, r0, r0), c(x0 - hh0, x0, x0 + hh0)), error = function(e) NULL)
            if (!is.null(fv0) && length(fv0) == 3L * length(i0)) {
              m0 <- length(i0)
              c0 <- -(fv0[(2L * m0 + 1L):(3L * m0)] - 2 * fv0[(m0 + 1L):(2L * m0)] + fv0[seq_len(m0)]) / (hh0 * hh0)
              is_sh <- is.finite(c0) & c0 > 25 / (scale * scale)
              if (any(is_sh)) sharp_at_x[bad[i0[is_sh]]] <- TRUE
            }
          }
        }
        update_best <- function(idx, cand_lm, cand_err, whole_support = FALSE) {
          fin_cand <- is.finite(cand_lm)
          if (!any(fin_cand)) return(invisible(NULL))
          # Track the largest mass seen by a reasonably resolved chart together
          # with its own error bound, so a coarse overestimate cannot veto a
          # tighter retry while a drop exceeding tight bounds is flagged.
          # A single whole-support retry must never discard mass already seen by
          # a piecewise cluster_cuts pass, nor discard a sharp local peak at x[r].
          seen_hi <- max_lm[idx]
          seen_err <- max_lm_err[idx]
          cand_e_fin <- ifelse(is.finite(cand_err), cand_err, 0)
          if (whole_support && has_cuts) {
            ref_hi <- pmax(seen_hi, ifelse(is.finite(init_lm_raw[idx]), init_lm_raw[idx], -Inf))
            tol_drop <- rep(1e-3, length(idx))
          } else {
            ref_hi <- seen_hi
            base_tol <- pmax(1e-3, 1.5 * (seen_err + cand_e_fin))
            tol_drop <- ifelse(sharp_at_x[idx], pmin(0.015, base_tol), base_tol)
          }
          mass_drop <- fin_cand & is.finite(ref_hi) & (cand_lm < ref_hi - tol_drop)
          eff_err <- cand_err
          if (any(mass_drop)) {
            eff_err[mass_drop] <- pmax(eff_err[mass_drop], abs(expm1(ref_hi[mass_drop] - cand_lm[mass_drop])))
          }
          resolved_cand <- fin_cand & is.finite(cand_err) & cand_err < 0.25
          better <- fin_cand & !mass_drop &
            ((!is.finite(err_r[idx]) & is.finite(eff_err)) | (eff_err < err_r[idx]))
          if (any(better)) {
            lm_r[idx[better]] <<- cand_lm[better]
            err_r[idx[better]] <<- eff_err[better]
          }
          # Update resolved-mass tracker: adopt higher resolved mass, or tighten
          # the reference when a lower-error candidate beats it within tolerance.
          upd_hi <- resolved_cand & !mass_drop & (!is.finite(seen_hi) | cand_lm > seen_hi |
                                                    (better & cand_err < seen_err))
          if (any(upd_hi)) {
            max_lm[idx[upd_hi]] <<- cand_lm[upd_hi]
            max_lm_err[idx[upd_hi]] <<- cand_err[upd_hi]
          }
          # If a newly resolved chart uncovers strictly more mass than the current
          # estimate beyond combined error bounds, reflect that discrepancy.
          cur_tol <- pmax(1e-3, 1.5 * (ifelse(is.finite(err_r[idx]), err_r[idx], 0) + cand_e_fin))
          mass_gain <- resolved_cand & is.finite(lm_r[idx]) & (cand_lm > lm_r[idx] + cur_tol) & !better
          if (any(mass_gain)) {
            disc <- abs(expm1(cand_lm[mass_gain] - lm_r[idx[mass_gain]]))
            err_r[idx[mass_gain]] <<- pmax(err_r[idx[mass_gain]], disc)
          }
          invisible(NULL)
        }
        retry_one <- function(idx, center_vec, scale_vec, ctrl) {
          res <- tryCatch(
            .ordinate_integrate(kernel, r[idx], center_vec, scale_vec,
                                lower[r[idx]], upper[r[idx]], ctrl, normalization_chart, method = rule),
            error = function(e) NULL
          )
          if (is.null(res)) return(invisible(NULL))
          points <<- max(points, res$points)
          update_best(idx, res$log_mass, res$error, whole_support = TRUE)
        }
        wide_sc <- pmax(scale, abs(x[r[bad]] - med))
        if (any(wide_sc > scale)) retry_one(bad, x[r[bad]], wide_sc, control)
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) retry_one(bad, rep(med, length(bad)), rep(scale, length(bad)), control)
        # If a material share of draws failed the initial pass, also cross-check
        # the remaining draws at the stratum median so remote draws cannot
        # silently step over a narrow spike concentrated near the bulk.
        if (length(bad) >= max(5L, as.integer(ceiling(0.05 * length(r))))) {
          other <- setdiff(seq_along(r), bad)
          if (length(other)) {
            retry_one(other, rep(med, length(other)), rep(scale, length(other)), control)
          }
        }
        bad <- which(!is.finite(err_r) | err_r >= 0.025)
        if (length(bad)) {
          # Estimate local conditional scale from 3-point curvature and distance
          # to any finite support boundary, then integrate via an exact 3-piece
          # domain split [lo, a] U [a, b] U [b, hi] around the local peak so the
          # local peak resolves cleanly WITHOUT compressing distant modes.
          rb <- r[bad]
          xb <- x[rb]
          lob <- lower[rb]
          hib <- upper[rb]
          d_bound <- pmin(xb - lob, hib - xb)
          h <- pmin(0.05 * scale, ifelse(is.finite(d_bound) & d_bound > 0, 0.25 * d_bound, 0.05 * scale))
          loc_sc <- ifelse(is.finite(d_bound) & d_bound > 0 & d_bound < 0.1 * scale, 0.25 * d_bound, scale)
          has_curv <- rep(FALSE, length(bad))
          ok_h <- is.finite(h) & h > 0 & (xb - h > lob) & (xb + h < hib)
          if (any(ok_h)) {
            idx_h <- which(ok_h)
            rh <- rb[idx_h]
            xh <- xb[idx_h]
            hh <- h[idx_h]
            f_vals <- tryCatch(
              kernel(c(rh, rh, rh), c(xh - hh, xh, xh + hh)),
              error = function(e) NULL
            )
            if (!is.null(f_vals) && length(f_vals) == 3L * length(idx_h)) {
              m_h <- length(idx_h)
              curv <- -(f_vals[(2L * m_h + 1L):(3L * m_h)] - 2 * f_vals[(m_h + 1L):(2L * m_h)] + f_vals[seq_len(m_h)]) / (hh * hh)
              use_c <- is.finite(curv) & curv > 0
              if (any(use_c)) {
                loc_sc[idx_h[use_c]] <- 1 / sqrt(curv[use_c])
                has_curv[idx_h[use_c]] <- TRUE
              }
            }
          }
          loc_sc <- pmax(1e-8 * scale, pmin(scale, loc_sc))
          has_local <- (has_curv & loc_sc < 0.5 * scale) |
            (is.finite(d_bound) & d_bound > 0 & d_bound < 0.1 * scale)
          rad <- 12 * loc_sc
          a_cut <- pmax(lob, xb - rad)
          b_cut <- pmin(hib, xb + rad)
          split_integrate <- function(idx_local, ctrl_use) {
            m_b <- length(idx_local)
            r_b <- r[idx_local]
            x_b <- x[r_b]
            lo_b <- lower[r_b]
            hi_b <- upper[r_b]
            sc_b <- loc_sc[match(idx_local, bad)]
            a_b <- a_cut[match(idx_local, bad)]
            b_b <- b_cut[match(idx_local, bad)]
            res_m <- tryCatch(
              .ordinate_integrate(kernel, r_b, x_b, sc_b, a_b, b_b, ctrl_use,
                                  normalization_chart, method = rule, allow_zero = TRUE),
              error = function(e) NULL
            )
            if (is.null(res_m)) return(invisible(NULL))
            points <<- max(points, res_m$points)
            lm_l <- rep(-Inf, m_b); err_l <- numeric(m_b)
            lm_u <- rep(-Inf, m_b); err_u <- numeric(m_b)
            has_l <- which(a_b > lo_b)
            if (length(has_l)) {
              c_l <- numeric(length(has_l))
              s_l <- numeric(length(has_l))
              for (k in seq_along(has_l)) {
                ii <- has_l[k]
                xl <- x_pool[x_pool > lo_b[ii] & x_pool < a_b[ii]]
                if (length(xl) >= 2L) {
                  c_l[k] <- stats::median(xl)
                  sd_l <- stats::sd(xl)
                  s_l[k] <- if (is.finite(sd_l) && sd_l > 0) max(sc_b[ii], min(scale, sd_l)) else scale
                } else if (length(xl) == 1L) {
                  c_l[k] <- xl[1L]
                  s_l[k] <- max(sc_b[ii], 0.25 * scale)
                } else {
                  c_l[k] <- if (is.finite(lo_b[ii])) 0.5 * (lo_b[ii] + a_b[ii]) else min(a_b[ii] - scale, med)
                  s_l[k] <- scale
                }
              }
              res_l <- tryCatch(
                .ordinate_integrate(kernel, r_b[has_l], c_l, s_l, lo_b[has_l], a_b[has_l], ctrl_use,
                                    normalization_chart, method = rule, allow_zero = TRUE),
                error = function(e) NULL
              )
              if (is.null(res_l)) return(invisible(NULL))
              points <<- max(points, res_l$points)
              lm_l[has_l] <- res_l$log_mass
              err_l[has_l] <- res_l$error
            }
            has_u <- which(b_b < hi_b)
            if (length(has_u)) {
              c_u <- numeric(length(has_u))
              s_u <- numeric(length(has_u))
              for (k in seq_along(has_u)) {
                ii <- has_u[k]
                xu <- x_pool[x_pool > b_b[ii] & x_pool < hi_b[ii]]
                if (length(xu) >= 2L) {
                  c_u[k] <- stats::median(xu)
                  sd_u <- stats::sd(xu)
                  s_u[k] <- if (is.finite(sd_u) && sd_u > 0) max(sc_b[ii], min(scale, sd_u)) else scale
                } else if (length(xu) == 1L) {
                  c_u[k] <- xu[1L]
                  s_u[k] <- max(sc_b[ii], 0.25 * scale)
                } else {
                  c_u[k] <- if (is.finite(hi_b[ii])) 0.5 * (b_b[ii] + hi_b[ii]) else max(b_b[ii] + scale, med)
                  s_u[k] <- scale
                }
              }
              res_u <- tryCatch(
                .ordinate_integrate(kernel, r_b[has_u], c_u, s_u, b_b[has_u], hi_b[has_u], ctrl_use,
                                    normalization_chart, method = rule, allow_zero = TRUE),
                error = function(e) NULL
              )
              if (is.null(res_u)) return(invisible(NULL))
              points <<- max(points, res_u$points)
              lm_u[has_u] <- res_u$log_mass
              err_u[has_u] <- res_u$error
            }
            lm_m <- res_m$log_mass
            err_m <- res_m$error
            m_top <- pmax(lm_l, lm_m, lm_u)
            ok_top <- is.finite(m_top)
            w_l <- ifelse(ok_top & is.finite(lm_l), exp(lm_l - m_top), 0)
            w_m <- ifelse(ok_top & is.finite(lm_m), exp(lm_m - m_top), 0)
            w_u <- ifelse(ok_top & is.finite(lm_u), exp(lm_u - m_top), 0)
            w_tot <- w_l + w_m + w_u
            lm_comb <- ifelse(ok_top & w_tot > 0, m_top + log(w_tot), NA_real_)
            err_comb <- rep(Inf, m_b)
            ok_c <- is.finite(lm_comb)
            if (any(ok_c)) {
              wt_c <- w_tot[ok_c]
              wl_c <- w_l[ok_c]; wm_c <- w_m[ok_c]; wu_c <- w_u[ok_c]
              c_l_e <- ifelse(wl_c > 1e-12 * wt_c, wl_c * err_l[ok_c], wl_c)
              c_m_e <- ifelse(wm_c > 1e-12 * wt_c, wm_c * err_m[ok_c], wm_c)
              c_u_e <- ifelse(wu_c > 1e-12 * wt_c, wu_c * err_u[ok_c], wu_c)
              bb_l <- ifelse(wl_c >= 0.01 * wt_c & (!is.finite(err_l[ok_c]) | err_l[ok_c] >= 0.05), err_l[ok_c], 0)
              bb_m <- ifelse(wm_c >= 0.01 * wt_c & (!is.finite(err_m[ok_c]) | err_m[ok_c] >= 0.05), err_m[ok_c], 0)
              bb_u <- ifelse(wu_c >= 0.01 * wt_c & (!is.finite(err_u[ok_c]) | err_u[ok_c] >= 0.05), err_u[ok_c], 0)
              err_comb[ok_c] <- pmax((c_l_e + c_m_e + c_u_e) / wt_c, bb_l, bb_m, bb_u)
            }
            update_best(idx_local, lm_comb, err_comb, whole_support = FALSE)
          }
          bad_local <- bad[has_local]
          if (length(bad_local)) split_integrate(bad_local, control)
          bad2 <- which(!is.finite(err_r) | err_r >= 0.025)
          if (length(bad2)) {
            ctrl_fine <- control
            ctrl_fine$normalization_points <- min(2048L, max(512L, 2L * as.integer(points)))
            xb2 <- x[r[bad2]]
            sc2 <- pmax(scale, abs(xb2 - med))
            retry_one(bad2, xb2, sc2, ctrl_fine)
            bad3 <- intersect(bad_local, which(!is.finite(err_r) | err_r >= 0.025))
            if (length(bad3)) split_integrate(bad3, ctrl_fine)
          }
        }
      }
      # Estimate unrepresentable IEEE-754 half-ULP tail mass at nonzero finite
      # support boundaries via a leading power-law check against finalized lm_r.
      probe_ulp_side <- function(r_vec, endpt_vec, opp_vec, is_lower) {
        out_lm <- rep(-Inf, length(r_vec))
        e_abs <- abs(endpt_vec)
        nz <- is.finite(e_abs) & e_abs > 0 & is.finite(lm_r)
        if (!any(nz)) return(out_lm)
        loc <- which(nz)
        ev <- endpt_vec[loc]
        ws <- abs(opp_vec[loc] - ev)
        toward_zero <- if (is_lower) ev < 0 else ev > 0
        pow2 <- 2^floor(log2(e_abs[loc]))
        step <- ifelse(toward_zero & (e_abs[loc] == pow2), 0.5 * pow2, pow2) * .Machine$double.eps
        delta_ulp <- 0.5 * step
        tiny <- ws <= 100 * delta_ulp
        if (any(tiny)) out_lm[loc[tiny]] <- Inf
        ok <- which(!tiny)
        if (!length(ok)) return(out_lm)
        lo_ok <- loc[ok]; ev_o <- ev[ok]; ws_o <- ws[ok]; du_o <- delta_ulp[ok]
        sgn <- if (is_lower) 1 else -1
        wide_ok <- ws_o > 4 * 32 * du_o
        if (any(wide_ok)) {
          iw <- which(wide_ok)
          lw <- lo_ok[iw]; rw <- r_vec[lw]; ev_w <- ev_o[iw]; du_w <- du_o[iw]
          z0 <- ev_w + sgn * 2 * du_w
          z1 <- ev_w + sgn * 32 * du_w
          dd0 <- abs(z0 - ev_w); dd1 <- abs(z1 - ev_w)
          g0 <- kernel(rw, z0) + log(dd0)
          g1 <- kernel(rw, z1) + log(dd1)
          has_g0 <- is.finite(g0)
          if (any(has_g0)) {
            ig <- which(has_g0)
            alpha <- (g1[ig] - g0[ig]) / log(16)
            bad_a <- !is.finite(alpha) | alpha <= 0.01
            if (any(bad_a)) {
              sig_bad <- bad_a & (g0[ig] - lm_r[lw[ig]] > -20)
              if (any(sig_bad)) out_lm[lw[ig[sig_bad]]] <- Inf
            }
            ok_a <- which(!bad_a)
            if (length(ok_a)) {
              ia <- ig[ok_a]; av <- alpha[ok_a]
              out_lm[lw[ia]] <- g0[ia] - av * log(2) - log(av)
            }
          }
        }
        nar <- which(!wide_ok)
        if (length(nar)) {
          ln <- lo_ok[nar]; rn <- r_vec[ln]; ev_n <- ev_o[nar]; ws_n <- ws_o[nar]; du_n <- du_o[nar]
          d2 <- 0.25 * ws_n
          d1 <- pmax(2 * du_n, pmin(0.05 * ws_n, 0.25 * d2))
          z1 <- ev_n + sgn * d1; z2 <- ev_n + sgn * d2
          dd1 <- abs(z1 - ev_n); dd2 <- abs(z2 - ev_n)
          valid <- is.finite(z1) & is.finite(z2) & (dd1 > 0) & (dd2 > dd1) &
            (if (is_lower) z1 > ev_n & z2 < opp_vec[ln] else z1 < ev_n & z2 > opp_vec[ln])
          if (any(valid)) {
            iv <- which(valid)
            g1 <- kernel(rn[iv], z1[iv]) + log(dd1[iv])
            g2 <- kernel(rn[iv], z2[iv]) + log(dd2[iv])
            has_g1 <- is.finite(g1)
            if (any(has_g1)) {
              ig <- which(has_g1)
              alpha <- (g2[ig] - g1[ig]) / log(dd2[iv[ig]] / dd1[iv[ig]])
              bad_a <- !is.finite(alpha) | alpha <= 0.01
              if (any(bad_a)) {
                sig_bad <- bad_a & (g1[ig] - lm_r[ln[iv[ig]]] > -20)
                if (any(sig_bad)) out_lm[ln[iv[ig[sig_bad]]]] <- Inf
              }
              ok_a <- which(!bad_a)
              if (length(ok_a)) {
                ia <- ig[ok_a]; a_v <- alpha[ok_a]
                out_lm[ln[iv[ia]]] <- g1[ia] - a_v * log(dd1[iv[ia]] / du_n[iv[ia]]) - log(a_v)
              }
            }
          }
        }
        out_lm
      }
      ulp_lo <- probe_ulp_side(r, lower[r], upper[r], TRUE)
      ulp_hi <- probe_ulp_side(r, upper[r], lower[r], FALSE)
      u_top <- pmax(ulp_lo, ulp_hi)
      has_ulp <- (u_top > -Inf) & is.finite(lm_r)
      if (any(has_ulp)) {
        ulp_tot_lm <- rep(-Inf, length(r))
        inf_u <- has_ulp & !is.finite(u_top)
        if (any(inf_u)) ulp_tot_lm[inf_u] <- Inf
        fin_u <- has_ulp & is.finite(u_top)
        if (any(fin_u)) {
          ulp_tot_lm[fin_u] <- u_top[fin_u] + log(
            ifelse(is.finite(ulp_lo[fin_u]), exp(ulp_lo[fin_u] - u_top[fin_u]), 0) +
            ifelse(is.finite(ulp_hi[fin_u]), exp(ulp_hi[fin_u] - u_top[fin_u]), 0)
          )
        }
        u_rel <- ifelse(is.finite(ulp_tot_lm), exp(ulp_tot_lm - lm_r), ifelse(ulp_tot_lm > 0, Inf, 0))
        err_r <- err_r + u_rel
        ulp_fail <- !is.finite(u_rel) | u_rel >= 0.005
        if (any(ulp_fail)) {
          err_r[ulp_fail] <- pmax(err_r[ulp_fail],
                                  0.05 + ifelse(is.finite(u_rel[ulp_fail]), u_rel[ulp_fail], 0))
        }
      }
      lm_all[loc_idx] <- lm_r
      err_all[loc_idx] <- err_r
    }
    log_mass[need_int] <- lm_all
    error[need_int] <- err_all
  }
  fallback <- 0L
  proposals <- 0L
  if (all_direct || all(dr_sel)) {
    adjustment <- numeric(size)
    check <- 0
  } else if (method == "qCMDE") {
    adjustment <- -log_mass
    check <- max(error)
  } else {
    nd_all <- which(!direct_mask)
    fitted <- nd_all[proposal[nd_all]]
    # A missing weight leaves the row to its normalized conditional density.
    log_w_all <- rep(NA_real_, n)
    if (length(fitted)) {
      weight <- .chen_weight(x[fitted], nuisance[fitted, , drop = FALSE], lower[fitted], upper[fitted],
                             stratum = if (is.null(stratum)) NULL else stratum[fitted],
                             several = length(unique(stratum[nd_all])) > 1L)
      fallback <- weight$fallback
      log_w_all[fitted] <- weight$log_weight
    }
    adjustment <- numeric(size)
    nd_sel <- which(!dr_sel)
    baseline <- kernel(rows[nd_sel], x[rows[nd_sel]])
    if (any(!is.finite(baseline))) .ordinate_error("Nonfinite sampled joint log density.")
    adjustment[nd_sel] <- log_w_all[rows[nd_sel]] - baseline
    # The integral of each importance-weighted row equals w(x)/p(x|nuisance).
    # Exclude direct rows that bypass proposal weighting via map$log_density.
    exact_row <- is.na(adjustment)
    adjustment[exact_row] <- -log_mass[exact_row]
    own <- nd_sel[!exact_row[nd_sel]]
    proposals <- length(own)
    check <- max(error[exact_row], if (length(own)) abs(stats::weighted.mean(exp(adjustment[own] + log_mass[own]), row_weight[own]) - 1))
  }
  mass <- 1
  mass_mcse <- 0
  scope <- "selected_continuous_rows_only"
  if (!is.null(population)) {
    if (!is.list(population) || !vector(population$chain) || !is.logical(population$active) ||
        length(population$chain) != length(population$active) || anyNA(population$active) ||
        sum(population$active) != n || any(population$chain[population$active] != chain)) {
      .ordinate_error("Inconsistent continuous and conditioned population identities.")
    }
    mass <- mean(population$active)
    if (mass < 1) {
      mass_mcse <- unname(.ordinate_precision(as.numeric(population$active),
        population$chain, unique(population$chain))["relative"])
      scope <- if (size == n) "complete_conditioned_chain" else "selected_active_rows_with_mass_bound"
    }
  }
  extra_quad_err <- 0
  used_direct <- FALSE
  stats <- vapply(at, function(t) {
    # Normalize and fit importance weights on the supplied chart. Only
    # the evaluation coordinates require the inverse and its Jacobian.
    if (is.null(inverse)) {
      terms <- kernel(rows, rep(t, size)) + adjustment
    } else {
      map <- inverse(rows, rep(t, size))
      if (!is.list(map) || !is.numeric(map$value) || !is.numeric(map$log_jacobian) ||
          length(map$value) != size || length(map$log_jacobian) != size ||
          anyNA(map$log_jacobian) || any(map$log_jacobian == Inf)) {
        .ordinate_error("Invalid evaluation coordinates or unresolved density Jacobian.")
      }
      if (!is.null(map$quadrature_error)) {
        qe <- map$quadrature_error
        if (length(qe)) extra_quad_err <<- max(extra_quad_err, qe, na.rm = TRUE)
      }
      use <- is.finite(map$log_jacobian)
      terms <- rep(-Inf, size)
      if (any(use)) {
        has_ld <- !is.null(map$log_density)
        row_direct <- if (has_ld) {
          ld <- map$log_density
          if (!is.numeric(ld) || length(ld) != size || any(ld[use] == Inf, na.rm = TRUE)) {
            .ordinate_error("Invalid direct log density values.")
          }
          use & !is.na(ld)
        } else rep(FALSE, size)
        if (any(row_direct)) {
          used_direct <<- TRUE
          terms[row_direct] <- map$log_density[row_direct]
        }
        rem <- use & !row_direct
        if (any(rem & dr_sel)) {
          .ordinate_error("Direct ordinate rows must return log_density.")
        }
        if (any(rem)) {
          if (!is.null(map$log_kernel)) {
            lk <- map$log_kernel
            if (!is.numeric(lk) || length(lk) != size || any(lk[rem] == Inf, na.rm = TRUE)) {
              .ordinate_error("Invalid inverse log kernel values.")
            }
            has_lk <- rem & !is.na(lk)
            no_lk <- rem & is.na(lk)
            if (any(has_lk)) terms[has_lk] <- lk[has_lk] + adjustment[has_lk] + map$log_jacobian[has_lk]
            if (any(no_lk)) terms[no_lk] <- kernel(rows[no_lk], map$value[no_lk]) + adjustment[no_lk] + map$log_jacobian[no_lk]
          } else {
            terms[rem] <- kernel(rows[rem], map$value[rem]) + adjustment[rem] + map$log_jacobian[rem]
          }
        }
      }
    }
    terms <- terms + log(row_weight)
    finite <- is.finite(terms)
    if (!any(finite)) {
      return(c(ordinate = 0, log_ordinate = -Inf, relative = NA_real_, ess = NA_real_,
               batch_var = 0, between_var = 0,
               share = NA_real_, finite = 0, sampling = NA_real_, branch = NA_real_))
    }
    peak <- max(terms)
    scaled <- exp(terms - peak)
    log_value <- log(mass) + log(mean(scaled)) + peak
    precision <- if (size == n || length(total_rows) == 1L) .ordinate_precision(scaled, chain[rows], unique(chain)) else {
      # The frequencies of the strata vary along the whole chains, so that the
      # error is that of a sequence with every row: the mean of its stratum, plus
      # the deviations of the used rows, which stand for the others.
      # The sums of deviations from one value keep equal values equal.
      value <- scaled / row_weight
      used <- group[rows]
      first <- value[match(seq_along(total_rows), used)]
      average <- first + rowsum(value - first[used], used, reorder = TRUE)[, 1L] / used_rows
      sequence <- average[group]
      sequence[rows] <- sequence[rows] + (total_rows / used_rows)[used] * (value - sequence[rows])
      whole <- .ordinate_precision(sequence, chain, unique(chain))
      whole["ess"] <- min(whole["ess"], size)
      whole
    }
    branch <- unname(precision["relative"])
    if (mass < 1 && size == n) {
      full <- numeric(length(population$active))
      full[population$active] <- scaled
      precision <- .ordinate_precision(full, population$chain, unique(population$chain))
      var_scale <- exp(2 * peak)
    } else if (mass < 1) {
      precision["relative"] <- branch + mass_mcse
      var_scale <- (mass * exp(peak))^2
    } else {
      var_scale <- exp(2 * peak)
    }
    sampling <- if (size == n) 0 else {
      partial <- which(used_rows < total_rows)
      variance <- vapply(partial, function(g) stats::var(scaled[group[rows] == g]), 0)
      sqrt(sum((1 - used_rows / total_rows)[partial] * used_rows[partial] * variance)) / sum(scaled)
    }
    c(ordinate = exp(log_value), log_ordinate = log_value,
      relative = unname(precision["relative"]), ess = unname(precision["ess"]),
      batch_var = unname(precision["batch_var"]) * var_scale,
      between_var = unname(precision["between_var"]) * var_scale,
      share = max(scaled) / sum(scaled), finite = sum(finite), sampling = sampling, branch = branch)
  }, numeric(10))
  quad_change <- max(c(error, extra_quad_err), na.rm = TRUE)
  norm_err <- max(check, extra_quad_err, na.rm = TRUE)
  list(values = unname(stats["ordinate", ]), log_values = unname(stats["log_ordinate", ]),
       active_mass = mass, active_mass_relative_mcse = mass_mcse, uncertainty_scope = scope,
       active_branch_relative_mcse = unname(stats["branch", ]),
       relative_mcse = unname(stats["relative", ]), ess = unname(stats["ess", ]),
       batch_variance = unname(stats["batch_var", ]),
       between_variance = unname(stats["between_var", ]),
       max_weight_share = unname(stats["share", ]), finite_terms = unname(stats["finite", ]),
       sampling_relative_mcse = unname(stats["sampling", ]),
       sampling_design = if (length(total_rows) > 1L) "stratified" else "srswor", method = method, ids = ids[rows],
       normalization_relative_error = norm_err, quadrature_relative_change = quad_change,
       exact = all(closed) && !used_direct, normalization_chart = normalization_chart,
       n_weight_fallbacks = fallback, n_proposals = proposals, normalization_points = points)
}

