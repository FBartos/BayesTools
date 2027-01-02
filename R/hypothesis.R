# Hypotheses about contrasts of parameters. This file reads the statements and
# computes the Bayes factors from the prior and the posterior of the contrasts,
# which the 'source' of a package supplies.

#' @rdname bt_hypothesis
#' @order 2
bt_hypothesis_source <- function(contrast, prior, draws, point, chain, labels = NULL, joint = NULL) {
  for (f in c(list(contrast, prior, draws, point), joint)) if (!is.function(f)) .hypothesis_invalid("Supply functions for the contrasts, the prior and the posterior.")
  list(contrast = contrast, prior = prior, draws = draws, point = point, chain = chain, labels = labels, joint = joint,
       cache = new.env(parent = emptyenv()))
}

# A point of the prior can miss a decimal bound by rounding: 0.1^2 is not
# exactly 0.01. Such a point is on the bound.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Point membership at a rounded bound
#'
#' Aligns structural values with the thresholds used by `.test_piece()` and `bt_linear_partition()`.
#'
#' @section Model and estimand of rounded point membership:
#' An atom on a bound belongs to its singleton cell. Treat a finite
#' value \eqn{x} as on a finite bound \eqn{b} when
#' \eqn{|x-b|\le 10^{-12}\max(|x|,|b|)}.
#'
#' @section Derivation:
#' Replace matching values by each bound in turn so that equality tests assign the atom to the boundary cell.
#'
#' @section What must not change:
#' Preserve the relative scale. A zero bound has no absolute tolerance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#'
#' @param points Values to align.
#' @param bounds Candidate boundaries.
#' @return Values after alignment.
#' @name bt_on_bounds
#' @noRd
NULL

#' @rdname bt_hypothesis
#' @order 4
bt_on_bounds <- function(points, bounds) {
  for (at in bounds[is.finite(bounds)]) points[is.finite(points) & abs(points - at) <= 1e-12 * pmax(abs(points), abs(at))] <- at
  points
}

.hypothesis_unavailable <- function(message) {
  stop(errorCondition(message, class = c("BayesTools_hypothesis_unavailable", "BayesTools_hypothesis_statement", "bt_error"), call = NULL))
}

.check_draws <- function(x, event, atom = logical(length(x))) {
  if (!length(x) || anyNA(x) || !is.logical(event) || anyNA(event) || sum(event) != length(x) || length(atom) != length(x) || anyNA(atom)) {
    .hypothesis_unavailable("The hypothesis needs posterior draws without missing values for its inclusion event.")
  }
}

# See .test_piece() for the model and derivation.
.in_region <- function(piece, x) {
  range <- piece$raw_range
  closed <- piece$raw_inclusive
  (x > range[1L] | closed[1L] & x == range[1L]) & (x < range[2L] | closed[2L] & x == range[2L])
}

.check_region <- function(p) {
  if (length(p) != 1L || !is.finite(p) || p <= 0 || p > 1) {
    .hypothesis_unavailable("Every hypothesis needs a positive prior probability.")
  }
}

# Partition a scalar axis at the distinct thresholds. The open intervals
# and individual endpoints are separate cells, so complements and unions
# preserve spikes instead of assigning all boundary mass to one side.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Probability of a Boolean region
#'
#' Combines the inequalities parsed by `.test_piece()` on one inclusion event.
#'
#' @section Model and estimand of Boolean constraints:
#' Let \eqn{B} be a Boolean function of intervals on contrasts
#' \eqn{T_j=w_j^\top X}. Within the same inclusion event estimate
#' \eqn{p=P(B)}, \eqn{q=P(B\mid y)} and the log probability update
#' \eqn{\log q-\log p}.
#'
#' @section Derivation:
#' 1. Require the same groups and event. When \eqn{T_j=c_j T} share
#'    a direction, take `ref` with largest absolute pivot. Map each
#'    bound by \eqn{c_{\rm ref}/c_j}, reversing
#'    order and endpoint flags for a negative ratio. Use declared units
#'    when all leaves share that declaration.
#' 2. Sort distinct `boundaries` and align rounding with `bt_on_bounds()`.
#'    Each interval indicator is constant on each open cell. Even cells
#'    are singleton bounds. `.region_value()` evaluates the tree on these
#'    flags and separately on the original contrast values at each atom.
#'
#' \deqn{p=\sum_{k\in\mathrm{selected}}\mathrm{mass\_cont}_k+\sum_a P(a)1_{B(a)}.}
#'
#' Accumulate the complementary cells and atoms in `p_comp`.
#' 3. For different directions `.joint_region()` averages the tree over
#'    joint prior rows, aligning every column to its raw bounds with
#'    `bt_on_bounds()`. Both paths average paired posterior indicators
#'    for `q`, aligning only marked posterior atoms.
#'
#' @section What must not change:
#' Preserve dependence. A union counts its intersection once. Use each atom's value in each leaf's units.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#'
#' @param source Model callbacks.
#' @param lhs Logical expression.
#' @return Region probabilities, posterior indicators and score.
#' @noRd
.region_expression <- function(source, lhs) {
  parts <- list()
  names <- source$labels
  visit <- function(text) {
    text <- trimws(text)
    for (symbol in c("\\|", "&")) {
      pieces <- bt_tokens(text, symbol, outside = TRUE, labels = names)
      if (length(pieces$op)) {
        if (any(!nzchar(pieces$terms))) .hypothesis_invalid("Use one & or | between two regions.")
        return(list(op = pieces$op[1L], children = lapply(pieces$terms, visit)))
      }
    }
    if (startsWith(text, "!")) return(list(op = "!", children = list(visit(substring(text, 2L)))))
    if (startsWith(text, "(") && endsWith(text, ")") &&
        !length(bt_tokens(text, "[<>=]", outside = TRUE, labels = names)$op)) {
      return(visit(substr(text, 2L, nchar(text) - 1L)))
    }
    if (length(bt_tokens(text, "[&|]", labels = names)$op)) .hypothesis_invalid("Use parentheses around complete region expressions.")
    leaf <- .test_piece(source, text, leaf = TRUE)
    if (leaf$kind != "region") .hypothesis_invalid("Combine inequalities and intervals in logical regions.")
    parts[[length(parts) + 1L]] <<- leaf
    list(index = length(parts))
  }
  tree <- visit(lhs)
  use_decl <- all(vapply(parts, function(p) .same_target_direction(p, parts[[1L]])$declared, logical(1)))
  piv_of <- function(p) if (use_decl) p$declared_pivot else p$pivot
  ref_idx <- which.max(abs(vapply(parts, piv_of, 0)))
  ref <- parts[[ref_idx]]
  for (part in parts) if (!setequal(part$groups, ref$groups) || !identical(part$event, ref$event)) {
    .hypothesis_invalid("Combine regions of one quantity, or of coefficients of one term.")
  }
  if (!all(vapply(parts, function(part) .same_target_direction(part, ref)$ok, NA))) return(.joint_region(source, lhs, tree, parts))
  # Project each leaf onto ref$target's OWN raw scale, avoiding /pivot * pivot
  # rounding when pivots match up to sign so exact structural atoms are preserved.
  ref_ranges <- vector("list", length(parts))
  ref_incs <- vector("list", length(parts))
  ref_piv <- piv_of(ref)
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    part_piv <- piv_of(part)
    if (part_piv == ref_piv) {
      ref_ranges[[i]] <- part$raw_range
      ref_incs[[i]] <- part$raw_inclusive
    } else if (part_piv == -ref_piv) {
      ref_ranges[[i]] <- rev(-part$raw_range)
      ref_incs[[i]] <- rev(part$raw_inclusive)
    } else {
      sc <- ref_piv / part_piv
      rr <- part$raw_range * sc
      if (sc < 0) {
        ref_ranges[[i]] <- rev(rr)
        ref_incs[[i]] <- rev(part$raw_inclusive)
      } else {
        ref_ranges[[i]] <- rr
        ref_incs[[i]] <- part$raw_inclusive
      }
    }
  }
  boundaries <- sort(unique(unlist(lapply(ref_ranges, function(rr) rr[is.finite(rr)]))))
  # Thresholds that differ by rounding are one.
  boundaries <- unique(bt_on_bounds(boundaries, rev(boundaries)))
  ref_ranges <- lapply(ref_ranges, bt_on_bounds, bounds = boundaries)
  prior <- source$prior(ref$target, boundaries, lapply(parts, `[[`, "target"))
  mass_cont <- prior$continuous
  cells <- seq_along(mass_cont)
  selected <- .region_value(tree, Map(function(rr, ii) {
    lower <- 2L * match(rr[1L], boundaries, nomatch = 0L)
    upper <- 2L * match(rr[2L], boundaries, nomatch = length(boundaries) + 1L)
    (cells > lower | (ii[1L] & cells == lower)) & (cells < upper | (ii[2L] & cells == upper))
  }, ref_ranges, ref_incs))
  p <- sum(mass_cont[selected])
  p_comp <- sum(mass_cont[!selected])
  if (length(prior$atoms)) {
    for (atom in prior$atoms) {
      leaf_bools <- lapply(seq_along(parts), function(i) {
        .in_region(parts[[i]], bt_on_bounds(atom$values[i], parts[[i]]$raw_range))
      })
      if (.region_value(tree, leaf_bools)) {
        p <- p + atom$probability
      } else {
        p_comp <- p_comp + atom$probability
      }
    }
  }
  ref$label <- lhs
  ref$complement <- paste0("!(", lhs, ")")
  ref$indicator <- .region_value(tree, lapply(parts, `[[`, "indicator"))
  ref$p <- p
  ref$p_comp <- p_comp
  ref$prior_draws <- attr(mass_cont, "draws")
  ref$prior_error <- attr(mass_cont, "error")
  ref$q <- mean(ref$indicator)
  .check_region(p)
  ref$score <- log(ref$q) - log(ref$p)
  ref$logical <- TRUE
  ref
}

# The tree of a logical expression, given the values of its regions
# See .region_expression() for the model and derivation.
.region_value <- function(node, values) {
  if (!is.null(node$index)) return(values[[node$index]])
  children <- lapply(node$children, .region_value, values = values)
  switch(node$op, "!" = !children[[1L]], "&" = Reduce("&", children), "|" = Reduce("|", children))
}

# A region of several contrasts, such as two differences between levels of a
# factor. Its prior probability comes from joint prior draws.
# See .region_expression() for the model and derivation.
.joint_region <- function(source, lhs, tree, parts) {
  if (is.null(source$joint)) .hypothesis_unavailable("The joint prior of these quantities is unavailable.")
  prior <- source$joint(lapply(parts, `[[`, "target"), parts[[1L]]$groups)
  if (!is.matrix(prior) || !nrow(prior) || ncol(prior) != length(parts) || anyNA(prior)) {
    .hypothesis_unavailable("The region needs joint prior draws of its quantities.")
  }
  inside <- .region_value(tree, lapply(seq_along(parts), function(i) {
    .in_region(parts[[i]], bt_on_bounds(prior[, i], parts[[i]]$raw_range))
  }))
  p <- mean(inside)
  .check_region(p)
  indicator <- .region_value(tree, lapply(parts, `[[`, "indicator"))
  q <- mean(indicator)
  first <- parts[[1L]]
  c(first[c("component", "groups", "condition_text", "event", "chain", "note")],
    list(label = lhs, complement = paste0("!(", lhs, ")"), kind = "region", method = "region",
         parameter = paste(first$groups, collapse = ", "), indicator = indicator, p = p, p_comp = 1 - p,
         prior_draws = nrow(prior), q = q, score = log(q) - log(p), logical = TRUE, joint = TRUE))
}

# One hypothesis: a point, a direction, an interval or a logical region
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence for a constraint against the encompassing model
#'
#' Supplies the scores compared by `bt_hypothesis()`.
#'
#' @section Model and estimand of the encompassing score:
#' Use the provider's prior and likelihood under one inclusion event.
#' For constraint \eqn{A}, target \eqn{s_A=\log[p(y\mid A)/p(y)]}.
#' A positive-mass restriction uses the normalized prior on \eqn{A}.
#' A continuous point fixes the contrast and retains the conditional
#' nuisance prior.
#'
#' @section Derivation:
#' 1. Move `target`'s offset to the bounds. For a difference
#'    \eqn{w^\top X+b} compare \eqn{w^\top X} to \eqn{-b}. Preserve
#'    `raw_range` and `raw_inclusive`. Sort nonzero weights by name.
#'    Divide by the largest magnitude with the first weight's sign
#'    (`pivot`). Reverse endpoints for negative pivots. `.same_target_direction()`
#'    accepts matching names and normalized declared or working weights
#'    within \eqn{8\epsilon\max(1,|x|,|y|)} per pair, with machine epsilon
#'    \eqn{\epsilon}.
#' 2. For a region or atom, integration of the restricted likelihood gives
#'
#' \deqn{p(y\mid A)=\frac{\int_A p(y\mid x)\,dP(x)}{P(A)}=p(y)\frac{P(A\mid y)}{P(A)}.}
#'
#' Sum prior cells selected by the operators for `p`. `.in_region()`
#' tests both raw endpoints, aligning only marked posterior atoms.
#' Use the mean retained indicator for `q` and `log(q) - log(p)`
#' for `score`. `.region_expression()` combines logical leaves.
#' 3. For a point, `source$point` supplies either an indicator and prior
#'    mass for the same update or `log_bf` against the point. Negate the
#'    latter for the point score. With compatible nuisance priors this
#'    equals log posterior height minus log prior height. The
#'    unconstrained score is zero.
#'
#' @section What must not change:
#' Strict comparisons omit the endpoint. Positive point probability calls for a mass update.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param source Model callbacks.
#' @param lhs One hypothesis.
#' @param leaf Defer prior scoring to the enclosing logical expression.
#' @return One constraint with score or a leaf with its posterior mask.
#' @noRd
.test_piece <- function(source, lhs, leaf = FALSE) {
  names <- source$labels
  if (!leaf && (length(bt_tokens(lhs, "[&|]", labels = names)$op) || startsWith(lhs, "!") ||
      (startsWith(lhs, "(") && endsWith(lhs, ")") && !length(bt_tokens(lhs, "[<>=]", TRUE, names)$op)))) {
    return(.region_expression(source, lhs))
  }
  if (identical(lhs, "unconstrained")) return(list(label = lhs, score = 0, kind = "full", p = 1, q = 1))
  inequality <- "(<=|>=|==|!=|=|<|>)"
  parsed <- bt_tokens(lhs, inequality, labels = names)
  op <- parsed$op
  terms <- parsed$terms
  if (!length(op) || length(op) > 2L || length(terms) != length(op) + 1L || any(!nzchar(terms))) {
    .hypothesis_invalid("Use a point, direction or interval comparison.")
  }
  if (length(op) == 2L) {
    target <- source$contrast(terms[2L])
    lower <- source$contrast(terms[1L])
    upper <- source$contrast(terms[3L])
    if (any(lower$weights != 0) || any(upper$weights != 0) || !all(op %in% c("<", "<=")) ||
        lower$offset >= upper$offset) .hypothesis_invalid("Specify an increasing interval with numeric endpoints.")
    label <- terms[2L]
    bounds <- bt_add_constants(c(lower$offset, upper$offset), -target$offset)
  } else {
    target <- source$contrast(terms[1L], terms[2L])
    label <- target$label
    bounds <- -target$offset
  }
  if (any(!is.finite(bounds))) .hypothesis_invalid("Hypothesis bounds must be finite.")
  if (!length(target$weights) || !any(target$weights != 0)) {
    stop(errorCondition("The statement must test a nonconstant target.",
                        class = c("BayesTools_linear_target_unavailable", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  point <- op[1L] %in% c("=", "==", "!=")
  if (leaf && point) .hypothesis_invalid("Use inequalities or intervals in a logical region.")
  kind <- if (point) "point" else "region"
  if (point) {
    range <- rep(bounds, 2L)
    inclusive <- c(TRUE, TRUE)
  } else if (length(op) == 2L) {
    range <- bounds
    inclusive <- op == "<="
  } else {
    lower <- startsWith(op, ">")
    range <- if (lower) c(bounds, Inf) else c(-Inf, bounds)
    inclusive <- rep(endsWith(op, "="), 2L)
  }
  # Preserve exact raw bounds/inclusivity for atom-exact partitions while also
  # keeping the canonical axis for cross-statement disjointness checks.
  raw_range <- range
  raw_inclusive <- inclusive
  # The direction does not depend on the order of the names in the statement.
  weights <- target$weights[target$weights != 0]
  weights <- weights[order(names(weights))]
  pivot <- unname(sign(weights[1L]) * max(abs(weights)))
  range <- range / pivot
  if (pivot < 0) {
    range <- rev(range)
    inclusive <- rev(inclusive)
  }
  decl_pivot <- NULL
  decl_dir <- NULL
  if (any(target$declared_base != 0)) {
    decl <- target$declared_base[target$declared_base != 0]
    decl <- decl[order(names(decl))]
    base_piv <- unname(sign(decl[1L]) * max(abs(decl)))
    decl_dir <- decl / base_piv
    decl_pivot <- target$declared_scale * base_piv
  }
  piece <- list(label = lhs, kind = kind, parameter = label, component = target$component,
                direction = weights / pivot, groups = target$gate,
                condition_text = target$condition_text,
                range = range, inclusive = inclusive,
                pivot = pivot, target = target,
                raw_range = raw_range, raw_inclusive = raw_inclusive,
                declared_pivot = decl_pivot, declared_direction = decl_dir)
  if (point) {
    result <- source$point(target, bounds, label)
    piece$event <- result$event
    piece$note <- result$note
    piece$groups <- if (is.null(result$groups)) target$gate else result$groups
    piece$label <- paste(terms[1L], "=", terms[2L])
    piece$complement <- paste(terms[1L], "!=", terms[2L])
    if (!is.null(result$indicator)) {
      # A point of positive prior probability is compared by its probability.
      .check_draws(result$indicator, result$event)
      p <- result[["p"]]
      if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 0 || p > 1 || !is.logical(result$indicator)) {
        .hypothesis_unavailable("The point needs its prior probability and the draws at its value.")
      }
      piece$chain <- source$chain
      piece <- c(piece, result[c("indicator", "p")], list(p_comp = 1 - result$p, q = mean(result$indicator), method = "region"))
      piece$prior_draws <- result$draws
      piece$prior_error <- result$error
      piece$score <- log(piece$q) - log(piece$p)
    } else {
      piece$score <- -result$log_bf
      piece <- c(piece, result[c("diagnostics", "warnings", "prior_density", "posterior_density", "method")])
    }
  } else {
    draws <- source$draws(target, bounds)
    x <- as.numeric(draws$values)
    fixed <- as.logical(draws$atom)
    .check_draws(x, draws$event, fixed)
    x[fixed] <- bt_on_bounds(x[fixed], bounds)
    inside <- .in_region(piece, x)
    if (length(op) == 2L) {
      other <- paste0("not (", lhs, ")")
      selected <- c(FALSE, op[1L] == "<=", TRUE, op[2L] == "<=", FALSE)
    } else {
      other <- paste(terms[1L], switch(op, ">" = "<=", ">=" = "<", "<" = ">=", "<=" = ">"), terms[2L])
      selected <- c(startsWith(op, "<"), endsWith(op, "="), startsWith(op, ">"))
    }
    p <- p_comp <- NA_real_
    q <- mean(inside)
    if (!leaf) {
      mass <- source$prior(target, bounds)
      p <- sum(mass[selected])
      p_comp <- sum(mass[!selected])
      piece$prior_draws <- attr(mass, "draws")
      piece$prior_error <- attr(mass, "error")
      .check_region(p)
      piece$score <- log(q) - log(p)
    }
    piece$groups <- if (is.null(draws$groups)) target$gate else draws$groups
    piece$note <- draws$note
    piece <- c(piece, list(indicator = inside, chain = source$chain, event = draws$event, method = "region",
                           p = p, p_comp = p_comp, q = q, complement = other))
  }
  piece
}

# See .test_partition() for the model and derivation.
.exact_cross_diff <- function(a1, b1, a2, b2) {
  if (a1 == 0 || b1 == 0) return(-sign(a2) * sign(b2))
  if (a2 == 0 || b2 == 0) return(sign(a1) * sign(b1))
  ea <- floor(log2(max(abs(a1), abs(a2))))
  eb <- floor(log2(max(abs(b1), abs(b2))))
  sa <- 2^(-ea)
  sb <- 2^(-eb)
  x1 <- a1 * sa; y1 <- b1 * sb
  x2 <- a2 * sa; y2 <- b2 * sb
  split_c <- 134217729
  p1 <- x1 * y1
  cx1 <- split_c * x1; x1h <- cx1 - (cx1 - x1); x1l <- x1 - x1h
  cy1 <- split_c * y1; y1h <- cy1 - (cy1 - y1); y1l <- y1 - y1h
  e1 <- ((x1h * y1h - p1) + x1h * y1l + x1l * y1h) + x1l * y1l
  p2 <- x2 * y2
  cx2 <- split_c * x2; x2h <- cx2 - (cx2 - x2); x2l <- x2 - x2h
  cy2 <- split_c * y2; y2h <- cy2 - (cy2 - y2); y2l <- y2 - y2h
  e2 <- ((x2h * y2h - p2) + x2h * y2l + x2l * y2h) + x2l * y2l
  dp <- p1 - p2
  if (abs(dp) > 4 * .Machine$double.eps * max(abs(p1), abs(p2))) return(dp)
  dp + (e1 - e2)
}

# See .test_piece() for the model and derivation.
.same_target_direction <- function(a, b) {
  same <- function(x, y) {
    !is.null(x) && !is.null(y) && identical(names(x), names(y)) &&
      all(abs(x - y) <= 8 * .Machine$double.eps * pmax(1, abs(x), abs(y)))
  }
  declared <- same(a$declared_direction, b$declared_direction)
  list(ok = declared || same(a$direction, b$direction), declared = declared)
}

.check_comparable <- function(a, b) {
  joint <- isTRUE(a$joint) || isTRUE(b$joint)
  if (!joint && !.same_target_direction(a, b)$ok || !setequal(a$groups, b$groups) ||
      (!is.null(a$event) && !is.null(b$event) && !identical(a$event, b$event))) {
    .hypothesis_unavailable("Compare hypotheses on the same target and inclusion event.")
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' One hypothesis against a mixture of the others
#'
#' Forms multiway and optional pairwise comparisons for `bt_hypothesis()`.
#'
#' @section Model and estimand of multiway evidence:
#' For \eqn{K>2} mutually exclusive restrictions of one target on the
#' same event, compare each with a model assigning equal prior weight to
#' each of the other \eqn{K-1} restricted models.
#'
#' @section Derivation:
#' 1. Exclude logical regions, negated points and unconstrained sides.
#'    Check common directions, groups and events. Compare oriented bounds
#'    \eqn{r/|p_l|} and \eqn{l/|p_r|}. At close point boundaries
#'    `.exact_cross_diff()` determines the sign of
#'    \eqn{r|p_r|-l|p_l|} after positive binary rescaling, adding product
#'    residuals near cancellation. For close region bounds in different
#'    units check nearby doubles in both raw scales. Check simultaneous
#'    membership on posterior rows and prior atoms too.
#' 2. Write \eqn{s_j} for the log score from `.test_piece()`. Marginalize
#'    the discrete model choice in the denominator before taking logs.
#'    With `peak` \eqn{m=\max_{j\ne i}s_j},
#'
#' \deqn{\log BF_i=s_i-m-\log\left[\frac1{K-1}\sum_{j\ne i}\exp(s_j-m)\right].}
#'
#' 3. `mass` stores the shifted exponentials. Its normalized values are
#'    the derivatives of the log denominator used in `.evidence_error_pct()`.
#'    If all other scores are negative infinity their mixture has zero
#'    evidence. Optional pairs use `.test_ratio()` in written order.
#'
#' @section What must not change:
#' Equal prior weights apply to models. Neither the union's prior mass nor the mean log score gives the denominator.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param pieces Evaluated constraints.
#' @param pairwise Include all pairs.
#' @param source Prior atom provider.
#' @return Comparisons with the other models and optional pairs.
#' @noRd
.test_partition <- function(pieces, pairwise, source) {
  ref <- pieces[[1L]]
  for (i in seq_along(pieces)) {
    a <- pieces[[i]]
    if (a$kind == "full" || isTRUE(a$negated) || isTRUE(a$logical)) .hypothesis_invalid("Use disjoint points and regions.")
    .check_comparable(a, ref)
    for (j in seq_len(i - 1L)) {
      b <- pieces[[j]]
      separated <- function(left, right) {
        use_decl <- .same_target_direction(left, right)$declared
        p_l_s <- if (use_decl) left$declared_pivot else left$pivot
        p_r_s <- if (use_decl) right$declared_pivot else right$pivot
        r_l <- if (p_l_s < 0) -left$raw_range[1L] else left$raw_range[2L]
        l_r <- if (p_r_s < 0) -right$raw_range[2L] else right$raw_range[1L]
        if (!is.finite(r_l) || !is.finite(l_r)) return(FALSE)
        inc_l <- if (p_l_s < 0) left$raw_inclusive[1L] else left$raw_inclusive[2L]
        inc_r <- if (p_r_s < 0) right$raw_inclusive[2L] else right$raw_inclusive[1L]
        q_l <- r_l / abs(p_l_s)
        q_r <- l_r / abs(p_r_s)
        if (!is.finite(q_l) || !is.finite(q_r) ||
            (r_l != 0 && q_l == 0) || (l_r != 0 && q_r == 0)) {
          .hypothesis_invalid("Hypothesis bounds are outside representable floating-point range.")
        }
        scale_q <- max(abs(q_l), abs(q_r))
        tol_q <- if (scale_q == 0) 0 else 8 * .Machine$double.eps * scale_q
        if (q_l < q_r - tol_q) return(TRUE)
        if (q_l > q_r + tol_q) return(FALSE)
        if (p_l_s == p_r_s) {
          return(r_l < l_r || (r_l == l_r && !(inc_l && inc_r)))
        }
        if (left$kind == "point" || right$kind == "point") {
          cd <- .exact_cross_diff(r_l, abs(p_r_s), l_r, abs(p_l_s))
          return(cd < 0 || (cd == 0 && !(inc_l && inc_r)))
        }
        # Within a few ULPs across distinct pivots: verify disjointness directly
        # under the exact forward IEEE-754 inequalities on neighboring doubles.
        ulp_of <- function(u) {
          if (u == 0) .Machine$double.xmin else max(2^(-1074), 2^(floor(log2(abs(u))) - 52))
        }
        u_grid <- unique(c(
          q_l, q_r, 0.5 * (q_l + q_r),
          q_l + (-4:4) * ulp_of(q_l),
          q_r + (-4:4) * ulp_of(q_r)
        ))
        in_piece <- function(pk, p_s, u) {
          v <- p_s * u
          if (any(!is.finite(v))) {
            .hypothesis_invalid("Hypothesis bounds are outside representable floating-point range.")
          }
          .in_region(pk, v)
        }
        !any(in_piece(left, p_l_s, u_grid) & in_piece(right, p_r_s, u_grid))
      }
      if (!separated(a, b) && !separated(b, a)) .hypothesis_invalid("The specified hypotheses overlap.")
    }
  }
  reg_idx <- which(vapply(pieces, function(p) !is.null(p$indicator), logical(1)))
  if (length(reg_idx) > 1L) {
    hits_post <- Reduce(`+`, lapply(pieces[reg_idx], function(p) as.integer(p$indicator)))
    if (any(hits_post > 1L)) .hypothesis_invalid("The specified hypotheses overlap.")
  }
  for (atom in source$prior(ref$target, numeric(0), lapply(pieces, `[[`, "target"))$atoms) {
    hits <- vapply(seq_along(pieces), function(k) {
      .in_region(pieces[[k]], bt_on_bounds(atom$values[k], pieces[[k]]$raw_range))
    }, NA)
    if (sum(hits) > 1L) .hypothesis_invalid("The specified hypotheses overlap.")
  }
  score <- vapply(pieces, function(x) x$score, numeric(1L))
  contrasts <- lapply(seq_along(pieces), function(i) {
    others <- score[-i]
    peak <- max(others)
    mass <- if (peak == -Inf) rep(1, length(others)) else exp(others - peak)
    .test_ratio(pieces[[i]], list(kind = "others", label = "others", members = pieces[-i],
                                 weights = mass / sum(mass), score = peak + log(mean(mass))))
  })
  pairs <- list()
  if (pairwise) {
    for (i in seq_along(pieces)) {
      for (j in which(seq_along(pieces) > i)) {
        pairs[[length(pairs) + 1L]] <- .test_ratio(pieces[[i]], pieces[[j]])
      }
    }
  }
  list(tests = contrasts, pairs = pairs)
}

# Influence values for region probabilities use each posterior indicator
# on the common retained population. Combining them before computing the
# variance retains their covariance, including overlapping regions. The error of
# prior probabilities from 'prior_draws' simulated draws is a bound, which a
# region and its complement attain.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Relative Monte Carlo error of a Bayes factor
#'
#' Propagates paired probability errors and supplied ordinate diagnostics for `.test_ratio()`.
#'
#' @section Model and estimand of evidence uncertainty:
#' Estimate \eqn{100\,\mathrm{SE}(\widehat{BF})/BF} to first order,
#' equivalently \eqn{100\,\mathrm{SE}(\log\widehat{BF})}. Regions
#' are measured on the same posterior chains. Simulated prior probabilities
#' come from a separate sample.
#'
#' @section Derivation:
#' 1. Differentiate the log ratio with respect to the component scores.
#'    `weights` are \eqn{+1,-1} for two sides. For a mixture denominator
#'    the negative weights are \eqn{-e^{s_j}/\sum_{k\ne i}e^{s_k}}.
#' 2. With event mask \eqn{E_i} and indicator \eqn{I_{ij}}, write
#'    \eqn{q_j=\overline{EI_j}/\bar E}. Differentiating the log of
#'    this quotient yields the joint influence trace `score`.
#'    \eqn{z_i=\frac{E_i}{\bar E}\sum_j w_j(I_{ij}/q_j-1)}.
#'    Use zero off event. `bt_mean_mcse()` estimates the error of the
#'    mean of this trace with chain boundaries intact.
#' 3. For simulated prior probabilities the binomial approximation to
#'    the log error is \eqn{\sqrt{(1-p_j)/(n_jp_j)}}. Sum these times
#'    \eqn{|w_j|} as `prior_error` to allow unknown correlations. An integrated
#'    probability has its standard error relative to \eqn{p_j} instead.
#'    Combine that term in quadrature with the posterior trace error.
#' 4. Add the absolute-weighted `relative_mcse` of point ordinates
#'    without paired traces as a bound and multiply by 100.
#'
#' @section What must not change:
#' Combine posterior indicators before estimating variance. Missing point diagnostics or a required zero posterior probability leave the error unavailable.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#'
#' @param left,right Numerator and denominator including any mixture members.
#' @return Approximate relative error in percent.
#' @noRd
.evidence_error_pct <- function(left, right) {
  parts <- list(left, right)
  weights <- c(1, -1)
  if (right$kind == "others") {
    parts <- c(list(left), right$members)
    weights <- c(1, -right$weights)
  }
  score <- NULL
  chain <- NULL
  error <- prior_error <- 0
  for (j in which(weights != 0)) {
    part <- parts[[j]]
    if (part$kind == "point" && is.null(part$indicator)) {
      if (is.null(part$diagnostics)) return(NA_real_)
      # Point estimates lack paired influence scores. Add their weighted
      # standard errors as a bound without assuming independence.
      error <- error + abs(weights[j]) * part$diagnostics$relative_mcse
    } else if (!is.null(part$indicator)) {
      if (part$q == 0) return(NA_real_)
      if (!is.null(part$prior_draws)) prior_error <- prior_error + abs(weights[j]) * sqrt((1 - part$p) / part$p / part$prior_draws)
      if (!is.null(part$prior_error)) prior_error <- prior_error + abs(weights[j]) * part$prior_error / part$p
      if (is.null(score)) {
        score <- numeric(length(part$event))
        chain <- part$chain
      }
      keep <- part$event
      if (length(keep) != length(score) || !identical(chain, part$chain) ||
          sum(keep) != length(part$indicator)) {
        .hypothesis_invalid("The region scores need aligned posterior draws.")
      }
      # Linearize log P(region | event) on the original timeline. Rows
      # outside the event have zero influence, preserving distances and lags.
      score[keep] <- score[keep] + weights[j] * (part$indicator / part$q - 1) / mean(keep)
    }
  }
  if (!is.null(score)) error <- error + sqrt(bt_mean_mcse(score, chain)^2 + prior_error^2)
  100 * error
}

# See bt_hypothesis() for the model and derivation.
.test_ratio <- function(left, right) {
  if (left$kind == "full" && right$kind == "full") .hypothesis_invalid("Both sides are unconstrained.")
  target <- if (left$kind == "full") right else left
  members <- if (right$kind == "others") right$members else list(right)
  parts <- c(list(left), members)
  points <- Filter(function(part) part$kind == "point" && is.null(part$indicator), parts)
  point <- if (length(points)) points[[1L]] else right
  diagnostics <- do.call(rbind, unname(lapply(points, function(part) part$diagnostics)))
  point_notes <- unlist(lapply(points, function(part) part$warnings), use.names = FALSE)
  notes <- unique(c(diagnostics$warnings[nzchar(diagnostics$warnings)], point_notes[nzchar(point_notes)]))
  log_bf <- left$score - right$score
  if (is.nan(log_bf)) {
    log_bf <- NA_real_
    notes <- c(notes, "The Bayes factor is undefined because no posterior draw supports either hypothesis.")
  } else if (is.infinite(log_bf)) {
    notes <- c(notes, "No posterior draw supports one of the hypotheses. The Bayes factor is beyond what the draws can estimate.")
  }
  list(log_bf = log_bf, parameter = target$parameter, component = target$component,
       method = if (length(points)) {
         indirect <- !left$kind %in% c("full", "others") && !right$kind %in% c("full", "others")
         paste0(if (indirect) "transitive ", "Savage-Dickey (", point$method, ")")
       } else if ("unconstrained" %in% c(left$label, right$label)) "encompassing prior" else "prior-posterior odds",
       error = .evidence_error_pct(left, right),
       groups = target$groups, condition_text = target$condition_text, note = target$note, event = target$event, alternative = left$label, null = right$label,
       prior_prob_alt = left[["p"]], posterior_prob_alt = left[["q"]],
       prior_prob_null = right[["p"]], posterior_prob_null = right[["q"]],
       prior_density = point$prior_density, posterior_density = point$posterior_density,
       warning = if (length(notes)) paste(notes, collapse = " / ") else NA_character_,
       diagnostics = diagnostics)
}

# See bt_hypothesis() for the model and derivation.
.complement <- function(piece) {
  .check_region(piece$p_comp)
  piece$kind <- "region"
  piece$label <- piece$complement
  piece$indicator <- !piece$indicator
  piece[c("p", "p_comp")] <- piece[c("p_comp", "p")]
  piece$score <- log1p(-piece$q) - log(piece$p)
  piece$q <- 1 - piece$q
  piece
}

# Compare the hypotheses of one statement, separated by vs
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Bayes factors for point and region statements
#'
#' Compares restrictions supplied by one model and reports their simulation errors.
#'
#' @section Model and estimand of a hypothesis comparison:
#' Under the same prior, likelihood and inclusion event, compare the
#' marginal likelihoods of alternative \eqn{A} and null \eqn{B}.
#' A lone region uses its complement as null. A lone `=`, `==` or `!=`
#' uses the point as null. Two explicit sides are compared in order.
#'
#' @section Derivation:
#' 1. `.test_piece()` gives log evidence against a common encompassing
#'    model. For an indicator, `.complement()` negates it, swaps prior
#'    masses and uses \eqn{\log(1-q)-\log p_{\rm comp}}. Excluding a
#'    continuous point leaves the encompassing law.
#' 2. `.test_ratio()` cancels the common denominator.
#'    \eqn{\log BF_{10}=s_A-s_B=\log p(y\mid A)-\log p(y\mid B)}.
#'    For complementary regions this is the change in log odds.
#'    A zero estimated numerator or denominator gives a boundary estimate.
#'    Two zeros leave the ratio undefined.
#' 3. For more than two hypotheses `.test_partition()` compares each to
#'    the equal mixture of the others. `.evidence_error_pct()` supplies
#'    the relative error. `.format_tests()` negates the log ratio for
#'    BF01 and exponentiates for display on the natural scale.
#'
#' @section What must not change:
#' Keep the direction of evidence and the conditioning event fixed. Reuse the same point evaluation for its negation.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis.R`
#' * `tests/testthat/test-maths-hypotheses.R`
#'
#' @param statement One hypothesis or comparison.
#' @param source Model callbacks and chain labels.
#' @param pairwise Include pairwise results for multiway tests.
#' @return Main tests and optional pairwise tests.
#' @name bt_hypothesis
#' @noRd
NULL

#' Test hypotheses about contrasts of parameters
#'
#' Read statements about contrasts of parameters and compute their Bayes factors.
#' The package that fits the model supplies the prior and the posterior of a contrast.
#'
#' @param statement One statement. A hypothesis is a point such as `x = 0`, a
#'   direction such as `x > z`, an interval such as `-1 < x < 1`, a
#'   combination of regions with `&`, `|` and `!`, or
#'   `unconstrained`. Separate hypotheses with spaces around `vs`.
#'   Use `=` or `==` for equality, `!=` for its complement and
#'   `<`, `<=`, `>` or `>=` for directions. Write intervals in increasing
#'   order with constant endpoints. Only inequalities and intervals can
#'   be combined in logical regions.
#' @param source The result of `bt_hypothesis_source`.
#' @param pairwise Also compare every pair of more than two hypotheses.
#' @param contrast A function of the texts `left` and `right` of two sides
#'   that returns their difference, or `left` alone if `right` is
#'   `NULL`: a list of named `weights`, the constant `offset`, and
#'   the `label` of the tested quantity. The optional `gate` names its
#'   inclusion events, and `declared_base` and `declared_scale` identify
#'   quantities written in several units. Optional `component` identifies
#'   the target and `condition_text` describes the inclusion event. The
#'   caller subtracts the offset from the bounds. Evaluate the weighted
#'   sum without the offset in the remaining callbacks.
#' @param prior A function of a contrast (`target`), increasing `bounds` and
#'   a list of `contrasts`. It returns the prior probabilities of the cells
#'   below, at, between and above the bounds. Given `contrasts`, it returns
#'   them as `continuous`, and lists the point masses that they leave out as
#'   `atoms`, each with its `probability` and the `values` of the contrasts.
#'   Probabilities from simulated prior draws have their number as the attribute
#'   `draws`, and those from an integration their standard error as the attribute `error`.
#'   Both add a bound on this error to that of the Bayes factor.
#' @param draws A function of a contrast and the `bounds` that returns the
#'   posterior `values` in retained order under the conditioning event, whether each is a point
#'   mass (`atom`), the `event` for all draws, the contributing
#'   `groups`, and optionally a `note`.
#' @param point A function of a contrast, a value and a label. It returns the
#'   `log_bf` against the value, `prior_density`, `posterior_density`,
#'   `method` and optional `diagnostics` with `relative_mcse` and
#'   `warnings`. The log Bayes factor is the natural logarithm of the
#'   ratio of prior to posterior density. For a value of positive prior probability `p`, it returns
#'   `p` and the `indicator` of the draws at the value, and the number of
#'   `draws` if `p` is simulated or its standard `error`. Both have
#'   `event`, `groups` and `note` as above.
#' @param chain The chain of each posterior draw.
#' @param labels Printed names of parameters that contain operators.
#' @param joint An optional function of a list of contrasts of one term and their
#'   `groups` that returns a matrix of joint prior draws under the conditioning event, with one column for
#'   each contrast. It allows regions such as `(f[b] > 0) & (f[c] > f[b])`.
#' @param tests,pairs Lists of the `tests` and `pairs` of statements.
#' @param conditional Whether to add inclusion footnotes. The source determines
#'   conditioning before the table is built.
#' @param logBF,BF01 Report natural logarithms and reverse the direction
#'   to evidence for the null, respectively. These options can be combined.
#' @param densities,probabilities,methods Add columns with the densities at a
#'   point, the probabilities of the regions, or the methods. Reversing
#'   the Bayes factor leaves the labels, densities and probabilities
#'   unchanged.
#' @param points,bounds Numeric values.
#' @param below,above,atom Probabilities below, above and at each increasing bound.
#'
#' @param x A hypothesis table or table set.
#' @param digits,scientific Display precision and use of scientific notation.
#' @param ... Additional print options for [bt_table()]. Leave empty for coercion.
#' @param name A column, field or table name.
#' @param i,j A column selector for one index, or row and column selectors.
#' @param drop Allow a single column to simplify to a vector.
#' @param row.names Optional row names for the exported data frame.
#' @param optional Keep export names without making them syntactically valid.
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @details
#' A single hypothesis is compared with its complement, and a point is the null
#' hypothesis, even when written as `!=`. With two explicit sides the
#' left side is the alternative and the right side is the null. The default
#' Bayes factor favors the alternative. A region has score equal to its
#' posterior probability divided by its prior probability. The unconstrained
#' score is one. The Bayes factor is the ratio of the two scores. Posterior
#' probabilities are fractions of the selected draws with equal row weights.
#'
#' Use distinct hypotheses on the same quantity and inclusion event.
#' A joint region can combine different contrasts of one term with matching
#' groups and event masks. Use a fresh source when changing the prior or
#' draws because the source caches evaluations by statement.
#' Each compared region must have positive prior probability. For a
#' single region this includes its complement. Two explicitly compared
#' regions may overlap. The score for `unconstrained` is one, so
#' `x > 0 vs unconstrained` reports the posterior probability of `x > 0`
#' divided by its prior probability. For a continuous point hypothesis
#' the score is posterior density divided by prior density.
#' A point of positive prior probability and its negation are compared by their
#' probabilities. For three or more hypotheses use disjoint points,
#' directions or intervals. Each is compared
#' with an equally weighted mixture of the others. Its score is divided
#' by the arithmetic mean of their scores. The result depends on how
#' the other hypotheses divide the parameter space.
#'
#' The optional `prior_prob_alt` and `posterior_prob_alt` columns give
#' the probability of the alternative under the selected prior and
#' posterior. The corresponding `prior_prob_null` and `posterior_prob_null`
#' are missing for `"others"`. A continuous point contributes a density
#' instead of a probability. The `prior_density` and `posterior_density`
#' columns describe the first continuous point in the comparison. For
#' a region compared with `"others"` they can therefore describe a point
#' among the other hypotheses. With several such points their order
#' determines which densities are displayed.
#'
#' The error of a Bayes factor
#' combines the Monte Carlo errors of the regions, including their covariance, with
#' those of the densities. A missing density error or an estimated region
#' probability of zero can leave `BF_error` missing. A finite error of
#' at least five percent adds a precision note. If no posterior draw
#' supports one of the regions, the
#' Bayes factor is zero or infinite, and it is missing if no draw supports either,
#' with a note in the table. Invalid statements raise `BayesTools_hypothesis_statement`.
#' Missing joint priors and inconsistent draws also raise
#' `BayesTools_hypothesis_unavailable`. A constant target raises
#' `BayesTools_linear_target_unavailable` and `BayesTools_hypothesis_unavailable`.
#'
#' `bt_on_bounds` moves a point mass that misses a bound only by rounding onto
#' the bound, such as `0.1^2` and `0.01`.
#'
#' @returns `bt_hypothesis_source()` returns the callbacks, chain identifiers,
#' labels and a cache in a list. `bt_on_bounds()` returns the adjusted
#' points using a relative tolerance of `1e-12`.
#' `bt_hypothesis()` returns lists `tests` and `pairs`. Each comparison
#' records `alternative`, `null`, `log_bf`, `method`, the relative Monte
#' Carlo error in percent (`error`), and the available probabilities,
#' densities, conditioning information and diagnostics.
#' `bt_hypothesis_table` returns a `bt_table`, or with pairs a
#' `bt_table_set`, of class `BayesTools_hypothesis_BF`. The main table has `warning`
#' (hidden in print), `Alternative`, `Null`, `BF` and `BF_error`. Optional
#' columns give prior and posterior densities, probabilities for each side
#' and the method. Use `$pairwise` for the comparisons in statement order.
#' Single brackets subset the main table, preserving its metadata when
#' possible. `as.data.frame()` stacks both tables with leading `component`
#' and `parameter` columns and names the evidence column `BF10`, `BF01`,
#' `logBF10` or `logBF01`. Printing returns the object invisibly.
#' `bt_partition_cells` returns the probabilities of the cells below, at,
#' between and above the bounds in order, or one for no bounds.
#'
#' @examples
#' x <- stats::rnorm(1000, 0.5)
#' source <- bt_hypothesis_source(
#'   contrast = function(left, right = NULL) {
#'     side <- if (is.null(right)) left else paste0("(", left, ") - (", right, ")")
#'     c(bt_affine(side, function(label) list(weights = c(x = 1), offset = 0)), list(label = left))
#'   },
#'   prior = function(target, bounds, contrasts = NULL) {
#'     p <- stats::pnorm(bounds / abs(target$weights))
#'     cells <- if (length(bounds)) bt_partition_cells(p, stats::pnorm(-bounds / abs(target$weights)), 0 * p) else 1
#'     if (is.null(contrasts)) cells else list(continuous = cells, atoms = list())
#'   },
#'   draws = function(target, bounds) {
#'     list(values = x * target$weights, atom = logical(1000), event = rep(TRUE, 1000), groups = "x")
#'   },
#'   point = function(target, at, label) stop("not available"),
#'   chain = rep(1, 1000)
#' )
#' test <- bt_hypothesis("x > 0", source)
#' bt_hypothesis_table(test$tests)
#' comparison <- bt_hypothesis("x < -1 vs -1 <= x <= 1 vs x > 1", source, pairwise = TRUE)
#' as.data.frame(bt_hypothesis_table(comparison$tests, comparison$pairs,
#'                                   probabilities = TRUE, methods = TRUE))
#' @aliases BayesTools_hypothesis_BF
#' @rdname bt_hypothesis
#' @order 1
bt_hypothesis <- function(statement, source, pairwise = FALSE) {
  parts <- bt_tokens(statement, "\\s+vs\\s+", labels = source$labels)$terms
  if (anyDuplicated(gsub("==", "=", gsub("\\s", "", parts), fixed = TRUE))) .hypothesis_invalid("The compared hypotheses are the same.")
  used <- character()
  evaluate <- function(x) {
    key <- trimws(x)
    can_cache <- nzchar(key) && nchar(key, type = "bytes") <= 1000L
    if (can_cache && exists(key, envir = source$cache, inherits = FALSE)) {
      entry <- get(key, envir = source$cache, inherits = FALSE)
      if (!key %in% used) for (w in entry$warnings) warning(w)
      used <<- c(used, key)
      return(entry$value)
    }
    used <<- c(used, key)
    captured <- list()
    res <- withCallingHandlers(
      .test_piece(source, x),
      warning = function(w) {
        captured[[length(captured) + 1L]] <<- w
      }
    )
    if (can_cache) assign(key, list(value = res, warnings = captured), envir = source$cache)
    res
  }
  pieces <- lapply(parts, function(x) {
    # A point and its negation share one evaluation.
    split <- bt_tokens(x, "(<=|>=|==|!=|=|<|>)", labels = source$labels)
    point <- length(split$op) == 1L && split$op %in% c("=", "==", "!=")
    if (point) x <- paste(split$terms, collapse = " = ")
    piece <- evaluate(x)
    if (point) {
      piece$negated <- split$op == "!="
      if (!piece$negated && !is.null(piece$indicator)) .check_region(piece[["p"]])
    }
    piece
  })
  if (length(pieces) > 2L) return(.test_partition(pieces, pairwise, source))
  first <- pieces[[1L]]
  if (length(pieces) == 1L) {
    if (first$kind == "full") .hypothesis_invalid("Supply a point or region.")
    if (is.null(first$indicator)) {
      other <- list(kind = "full", score = 0, label = first$complement)
    } else {
      .check_region(first[["p"]])
      other <- .complement(first)
    }
    # A point is the null hypothesis.
    test <- if (first$kind == "point") .test_ratio(other, first) else .test_ratio(first, other)
  } else {
    second <- pieces[[2L]]
    if (first$kind != "full" && second$kind != "full") .check_comparable(first, second)
    # A point without prior probability leaves the whole distribution.
    sides <- lapply(pieces, function(piece) {
      if (!isTRUE(piece$negated)) return(piece)
      if (is.null(piece$indicator)) return(list(kind = "full", score = 0, label = piece$complement))
      .complement(piece)
    })
    test <- .test_ratio(sides[[1L]], sides[[2L]])
  }
  list(tests = list(test), pairs = list())
}

#' @rdname bt_hypothesis
#' @order 3
bt_hypothesis_table <- function(tests, pairs = list(), conditional = TRUE, logBF = FALSE, BF01 = FALSE,
                                densities = FALSE, probabilities = FALSE, methods = FALSE) {
  rows <- function(tests, ...) .format_tests(tests, conditional, logBF, BF01, densities, probabilities, methods, ...)
  out <- rows(tests)
  if (length(pairs)) {
    out <- bt_table_set(
      tables = list("hypothesis" = out, "hypothesis/pairwise" = rows(pairs, id = "hypothesis/pairwise",
        title = "Pairwise comparisons", component = "hypothesis/pairwise")),
      id = "BayesTools_hypothesis_BF", metadata = list(density_diagnostics = out$metadata$density_diagnostics)
    )
  }
  class(out) <- c("BayesTools_hypothesis_BF", class(out))
  out
}

# See bt_hypothesis() for the model and derivation.
.format_tests <- function(tests, conditional, logBF, BF01, densities, probabilities, methods,
                          id = "hypothesis", title = NULL, component = "hypothesis") {
  column <- function(fld, fallback = NA_real_) {
    vapply(tests, function(result) if (is.null(result[[fld]])) fallback else result[[fld]],
           fallback, USE.NAMES = FALSE)
  }
  raw_log_bf10 <- column("log_bf")
  log_values <- raw_log_bf10 * if (BF01) -1 else 1
  export_bf <- paste0(if (logBF) "log", if (BF01) "BF01" else "BF10")
  bf_title <- if (logBF) paste0("log(", if (BF01) "BF01" else "BF10", ")") else if (BF01) "BF01" else "BF10"

  df <- data.frame(
    warning = column("warning", NA_character_),
    Alternative = column("alternative", ""),
    Null = column("null", ""),
    BF = if (logBF) log_values else exp(log_values),
    BF_error = column("error"),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  col_specs <- list(
    bt_column_spec("warning", "warning", type = "string", visible = FALSE),
    bt_column_spec("Alternative", "Alternative:", type = "string"),
    bt_column_spec("Null", "Null:", type = "string"),
    bt_column_spec(
      "BF", bf_title, type = "bf",
      bf = list(kind = "hypothesis", direction = if (BF01) "01" else "10",
                scale = if (logBF) "log" else "linear"),
      export_name = export_bf
    ),
    bt_column_spec("BF_error", "error%(BF)", type = "percent")
  )
  if (densities) {
    df$prior_density <- column("prior_density")
    df$posterior_density <- column("posterior_density")
    col_specs <- c(col_specs, list(
      bt_column_spec("prior_density", "prior_density", type = "number"),
      bt_column_spec("posterior_density", "posterior_density", type = "number")
    ))
  }
  if (probabilities) {
    for (field in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      df[[field]] <- column(field)
      col_specs[[length(col_specs) + 1L]] <- bt_column_spec(field, field, type = "prob")
    }
  }
  if (methods) {
    df$method <- column("method", "")
    col_specs[[length(col_specs) + 1L]] <- bt_column_spec("method", "method", type = "string")
  }

  n_rows <- nrow(df)
  row_ids <- paste0(id, ":", seq_len(n_rows), recycle0 = TRUE)
  param_col <- column("parameter", "")
  rows_df <- data.frame(
    id = row_ids,
    component = rep(component, n_rows),
    parameter = param_col,
    label = as.character(seq_len(n_rows)),
    role = rep("hypothesis", n_rows),
    target = column("component", ""),
    stringsAsFactors = FALSE
  )

  cells_df <- if (n_rows) {
    data.frame(
      row_id = row_ids,
      column = rep("BF", n_rows),
      bound_operator = rep(NA_character_, n_rows),
      status = ifelse(is.na(df$BF), "unavailable", "ok"),
      reason = rep(NA_character_, n_rows),
      log_bf10 = raw_log_bf10,
      stringsAsFactors = FALSE
    )
  } else NULL

  dens_rows <- unname(lapply(tests, function(x) {
    d <- x$diagnostics
    if (is.data.frame(d)) as.data.frame(unclass(d), stringsAsFactors = FALSE, check.names = FALSE) else NULL
  }))
  dens_diag <- do.call(rbind, Filter(Negate(is.null), dens_rows))
  if (is.data.frame(dens_diag)) rownames(dens_diag) <- NULL

  fn_list <- list()
  if (n_rows) {
    fn_texts <- vapply(tests, function(test) {
      if (!is.null(test$note)) return(test$note)
      if (!conditional || is.null(test$event)) return("")
      text <- if (!is.null(test$condition_text) && nzchar(test$condition_text)) {
        test$condition_text
      } else if (length(test$groups) == 1L) {
        "its inclusion"
      } else {
        "inclusion of at least one of the contributing terms"
      }
      sprintf("%s: conditional on %s (posterior probability %.3f).",
              paste(test$groups, collapse = ", "), text, mean(test$event))
    }, "", USE.NAMES = FALSE)
    for (k in which(nzchar(fn_texts))) {
      fn_list[[length(fn_list) + 1L]] <- list(text = fn_texts[k], row_ids = row_ids[k])
    }
  }
  warn_notes <- .format_hypothesis_notes(df, dens_rows, row_ids = row_ids)

  bt_table(
    id = id,
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = title,
    component = component,
    cells = cells_df,
    footnotes = fn_list,
    warnings = warn_notes,
    metadata = list(
      show_row_names = FALSE,
      bf_label = export_bf,
      raw_log_BF = raw_log_bf10,
      raw_BF = exp(raw_log_bf10),
      density_rows = dens_rows,
      density_diagnostics = dens_diag
    )
  )
}

.format_hypothesis_notes <- function(raw, density_rows = NULL, row_ids = NULL) {
  n <- nrow(raw)
  if (n == 0L) return(list())
  known_prec <- c(
    "high error%(BF)", "low ESS", "largest contribution at least 20%",
    "fewer than 100 finite contributions", "check normalization stability",
    "marginal proposal used for an unidentified conditional fit",
    "precision target missed (extend MCMC sampling)",
    "precision target missed (increase density_control$samples)"
  )
  out <- list()
  has_pair_cols <- all(c("Alternative", "Null") %in% names(raw))
  has_err <- "BF_error" %in% names(raw)
  has_warn <- "warning" %in% names(raw)
  for (i in seq_len(n)) {
    rid <- if (!is.null(row_ids) && length(row_ids) >= i) row_ids[i] else character(0)
    comp <- if (has_pair_cols) paste(raw$Alternative[i], "vs", raw$Null[i]) else paste("Row", i)
    d_i <- if (is.list(density_rows) && length(density_rows) >= i) density_rows[[i]] else NULL
    has_ord <- is.data.frame(d_i) && nrow(d_i) > 0L
    row_prec <- character()
    row_other <- character()
    if (has_warn && !is.na(raw$warning[i]) && nzchar(raw$warning[i])) {
      parts <- trimws(strsplit(raw$warning[i], ";", fixed = TRUE)[[1L]])
      for (pt in parts) {
        if (!nzchar(pt)) next
        tokens <- trimws(strsplit(pt, ",", fixed = TRUE)[[1L]])
        if (all(tokens %in% known_prec)) {
          row_prec <- c(row_prec, tokens)
        } else {
          row_other <- c(row_other, pt)
        }
      }
    }
    if (has_err && is.finite(raw$BF_error[i]) && raw$BF_error[i] >= 5) {
      row_prec <- unique(c("high error%(BF)", row_prec))
    } else {
      row_prec <- unique(row_prec)
    }
    if (length(row_prec)) {
      all_used <- has_ord && "all_rows_used" %in% names(d_i) && isTRUE(all(d_i$all_rows_used))
      remedy <- if (has_ord && "all_rows_used" %in% names(d_i) && !all_used) {
        "Increase 'samples' in 'density_control' or draw more MCMC samples."
      } else {
        "Draw more MCMC samples for higher precision."
      }
      txt <- paste0("Note: Check precision for ", comp, " (", paste(row_prec, collapse = ", "), "). ", remedy)
      out[[length(out) + 1L]] <- list(
        text = txt,
        row_ids = rid,
        columns = if (length(rid)) "BF" else character(0)
      )
    }
    for (oth in unique(row_other)) {
      out[[length(out) + 1L]] <- list(text = oth, row_ids = rid, columns = character(0))
    }
  }
  out
}

#' @rdname bt_hypothesis
#' @order 6
print.BayesTools_hypothesis_BF <- function(x, digits = NULL, scientific = TRUE, ...) {
  if (!isTRUE(scientific) && !isFALSE(scientific)) .bt_table_error("Use TRUE or FALSE for 'scientific'.")
  dots <- .bt_bf_print_dots(list(...))
  printer <- if (inherits(x, "bt_table_set")) print.bt_table_set else print.bt_table
  do.call(printer, c(list(x, digits = digits, scientific = scientific), dots))
}

#' @rdname bt_hypothesis
#' @order 8
`$.BayesTools_hypothesis_BF` <- function(x, name) {
  if (inherits(x, "bt_table_set")) {
    if (name %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
      return(.subset2(x, name))
    }
    tbls <- .subset2(x, "tables")
    if (identical(name, "pairwise")) return(tbls[["hypothesis/pairwise"]])
    if (name %in% names(tbls)) return(tbls[[name]])
    main <- tbls[["hypothesis"]]
    if (!is.null(main)) return(`[[`(main, name))
    return(NULL)
  }
  NextMethod("$")
}

#' @rdname bt_hypothesis
#' @order 10
`[[.BayesTools_hypothesis_BF` <- function(x, i, ...) {
  if (inherits(x, "bt_table_set") && ...length() == 0L && is.character(i) && length(i) == 1L) {
    if (i %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
      return(.subset2(x, i))
    }
    tbls <- .subset2(x, "tables")
    if (identical(i, "pairwise")) return(tbls[["hypothesis/pairwise"]])
    if (i %in% names(tbls)) return(tbls[[i]])
    main <- tbls[["hypothesis"]]
    if (!is.null(main)) return(`[[`(main, i))
  }
  NextMethod("[[")
}

#' @rdname bt_hypothesis
#' @order 9
`[.BayesTools_hypothesis_BF` <- function(x, i, j, ..., drop = TRUE) {
  tbl <- if (inherits(x, "bt_table_set")) .subset2(x, "tables")[["hypothesis"]] else x
  n_args <- nargs() - !missing(drop)
  if (n_args == 2L && !missing(i)) {
    row_arg <- NULL
    col_arg <- i
    keep_table <- TRUE
  } else {
    row_arg <- if (missing(i)) NULL else i
    col_arg <- if (missing(j)) NULL else j
    keep_table <- is.null(col_arg) || !isTRUE(drop) || length(col_arg) > 1L
  }
  if (keep_table) {
    sub <- tryCatch(bt_table_subset(tbl, i = row_arg, j = col_arg),
                    BayesTools_table_error = function(e) NULL)
    if (!is.null(sub)) {
      class(sub) <- c("BayesTools_hypothesis_BF", "bt_table")
      return(sub)
    }
  }
  df <- .subset2(tbl, "data")
  rownames(df) <- make.unique(.subset2(tbl, "rows")$label)
  if (n_args == 2L && !missing(i)) return(df[i])
  if (missing(drop)) {
    if (missing(i) && missing(j)) return(df[, , drop = FALSE])
    if (missing(i)) return(df[, j])
    if (missing(j)) return(df[i, , drop = FALSE])
    return(df[i, j])
  }
  if (missing(i) && missing(j)) return(df[, , drop = drop])
  if (missing(i)) return(df[, j, drop = drop])
  if (missing(j)) return(df[i, , drop = drop])
  df[i, j, drop = drop]
}

#' @rdname bt_hypothesis
#' @order 7
as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL, optional = FALSE,
                                                   stringsAsFactors = FALSE, ...) {
  if (!isTRUE(stringsAsFactors) && !isFALSE(stringsAsFactors)) .bt_table_error("Supply TRUE or FALSE for 'stringsAsFactors'.")
  df <- NextMethod("as.data.frame")
  if (!optional) names(df) <- make.names(names(df), unique = TRUE)
  if (stringsAsFactors) {
    for (id in names(df)) if (is.character(df[[id]])) df[[id]] <- factor(df[[id]])
  }
  df
}
