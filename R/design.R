# Each row of the column specification identifies one product of predictor
# coordinates. Zero means that the axis is absent. Interactions, prediction
# and changes of basis use these same coordinates, irrespective of labels.
.design_stop <- function(message, class = "BayesTools_design_input") {

  stop(errorCondition(message, class = c(class, "BayesTools_design_error", "bt_error"), call = NULL))
}

.design_check <- function(design) {

  if (!inherits(design, "bt_design") || !is.environment(design) ||
      !environmentIsLocked(design) || !identical(design$version, 1L) ||
      !is.matrix(design$matrix) || !identical(colnames(design$matrix), design$ids) ||
      !identical(rownames(design$columns), design$ids) ||
      length(design$terms) != length(design$ids)) {
    .design_stop("Expected a design created by bt_design().")
  }
}

.design_data <- function(data) {

  if (!is.data.frame(data) || anyNA(names(data)) || any(!nzchar(names(data))) ||
      anyDuplicated(names(data))) {
    .design_stop("Use a data frame with distinct, nonempty column names.")
  }
}

.design_names <- function(x) {

  is.character(x) && !anyNA(x) && all(grepl("^[A-Za-z][A-Za-z0-9._]*$", x)) &&
    !any(grepl("__xXx__", x, fixed = TRUE))
}

.design_terms <- function(formula, data) {

  if (!inherits(formula, "formula") || length(formula) != 2L) {
    .design_stop("Use a one-sided formula such as ~ x * group.")
  }
  parsed <- tryCatch(stats::terms(formula, data = data), error = function(e) {
    .design_stop(paste("Cannot resolve the design formula.", conditionMessage(e)))
  })
  expressions <- as.list(attr(parsed, "variables"))[-1L]
  if (!all(vapply(expressions, is.symbol, logical(1)))) {
    .design_stop("Only named columns and their interactions are supported. Compute transformed columns in the data first.")
  }
  labels <- attr(parsed, "term.labels")
  parts <- strsplit(labels, ":", fixed = TRUE)
  variables <- unique(as.character(unlist(parts, use.names = FALSE)))
  if (!.design_names(variables) || "intercept" %in% variables) {
    .design_stop("Predictors must have simple names. 'intercept' and '__xXx__' are reserved.")
  }
  missing <- setdiff(variables, names(data))
  if (length(missing)) {
    .design_stop(paste("Missing design columns:", paste(missing, collapse = ", ")))
  }
  if (attr(parsed, "intercept") == 1L) {
    labels <- c("intercept", labels)
    parts <- c(list(character()), parts)
  }
  if (!length(labels)) .design_stop("The formula has no design columns.")
  list(variables = variables, labels = labels, parts = parts, factors = attr(parsed, "factors"))
}

.design_contrasts <- function(levels, contrast) {

  choices <- c("meandif", "orthonormal", "treatment", "independent", "cumulative", "cumulative_levels")
  if (!is.character(contrast) || !is.vector(contrast) || !length(contrast) ||
      !all(contrast %in% choices)) {
    .design_stop(paste("Choose a contrast from", paste(choices, collapse = ", ")))
  }
  if (length(contrast) == 1L && is.null(names(contrast))) {
    contrast <- stats::setNames(rep(contrast, length(levels)), names(levels))
  } else if (anyDuplicated(names(contrast)) || !setequal(names(contrast), names(levels))) {
    .design_stop("Name exactly one contrast for each categorical predictor.")
  }
  contrast[names(levels)]
}

.design_codes <- function(levels, contrast) {

  k <- length(levels)
  if (contrast == "independent") return(diag(k))
  if (k < 2L) .design_stop("A factor contrast requires at least two levels.")
  if (contrast == "treatment") return(diag(k)[, -1L, drop = FALSE])
  if (contrast %in% c("cumulative", "cumulative_levels")) {
    code <- 1 * outer(seq_len(k), seq_len(k), ">=")
    return(if (contrast == "cumulative") code[, -1L, drop = FALSE] else code)
  }

  # Helmert column j has squared length j(j+1). The orthonormal basis
  # projects onto the centred space with diagonal 1 - 1/k. Normalizing
  # that diagonal gives unit prior variance on every level deviation.
  j <- seq_len(k - 1L)
  diagonal <- if (contrast == "meandif") (k - 1) / k else 1
  sweep(unname(stats::contr.helmert(k)), 2L, sqrt(j * (j + 1) * diagonal), "/")
}

.factor_contrast <- function(n, contrasts, type) {

  if (!isTRUE(contrasts) && !isFALSE(contrasts)) {
    .design_stop("Set 'contrasts' to TRUE or FALSE.")
  }
  if (!is.null(dim(n))) .design_stop("Supply a level count or a vector of levels.")
  k <- if (length(n) == 1L && is.numeric(n)) n else length(n)
  min_k <- if (type == "independent") 1L else 2L
  if (!is.numeric(k) || !is.finite(k) || k != floor(k) || k < min_k) {
    .design_stop("Not enough degrees of freedom to define contrasts.")
  }
  k <- as.integer(k)
  if (!contrasts || type == "independent") return(diag(k))
  .design_codes(seq_len(k), type)
}

contr.meandif <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "meandif")
contr.orthonormal <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "orthonormal")
contr.independent <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "independent")

bt_term_id <- function(term, prefix = NULL) {
  if (!is.character(term) || anyNA(term)) {
    .design_stop("Supply character term names.")
  }
  encoded <- gsub(":", "__xXx__", term, fixed = TRUE)
  if (is.null(prefix)) return(encoded)
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) || !.design_names(prefix)) {
    .design_stop("Supply a valid single prefix.")
  }
  paste0(prefix, "_", encoded)
}

bt_term_label <- function(id) {
  if (!is.character(id) || anyNA(id)) {
    .design_stop("Supply character term identifiers.")
  }
  gsub("__xXx__", ":", id, fixed = TRUE)
}

.design_layout <- function(spec, codes, prefix, positions = NULL) {

  blocks <- lapply(seq_along(spec$parts), function(j) {
    part <- spec$parts[[j]]
    axes <- lapply(part, function(v) {
      if (!is.null(positions) && !is.null(positions[[j]][[v]])) return(positions[[j]][[v]])
      if (is.null(codes[[v]])) 1L else seq_len(ncol(codes[[v]]))
    })
    # As in a model matrix, the first axis varies fastest within a term.
    indices <- if (length(axes)) expand.grid(axes, KEEP.OUT.ATTRS = FALSE)
    n <- if (length(axes)) nrow(indices) else 1L
    block <- matrix(0L, n, length(spec$variables), dimnames = list(NULL, spec$variables))
    if (length(part)) block[, part] <- as.matrix(indices)
    block
  })
  widths <- vapply(blocks, nrow, integer(1))
  terms <- rep(spec$labels, widths)
  ids <- bt_term_id(terms, prefix)
  multi <- rep(widths > 1L, widths)
  ids[multi] <- paste0(ids[multi], "[", sequence(widths)[multi], "]")
  if (anyDuplicated(ids)) .design_stop("Several terms resolve to the same coefficient ID.")
  columns <- do.call(rbind, blocks)
  rownames(columns) <- ids
  list(terms = terms, ids = ids, columns = columns)
}

.design_categorical <- function(x) {

  is.null(dim(x)) && (is.factor(x) || is.character(x) || is.logical(x))
}

.design_numeric <- function(x) {

  is.numeric(x) && is.null(dim(x)) && (!is.object(x) || identical(class(x), "AsIs")) && all(is.finite(x))
}

.design_matrix <- function(design, data, average = character()) {

  missing <- setdiff(design$variables, names(data))
  if (length(missing)) {
    .design_stop(paste("Missing design columns:", paste(missing, collapse = ", ")))
  }
  out <- matrix(1, nrow(data), length(design$ids), dimnames = list(rownames(data), design$ids))
  for (v in design$variables) {
    x <- data[[v]]
    if (v %in% design$logical_numeric && is.logical(x)) x <- as.numeric(x)
    rank <- design$columns[, v]
    active <- which(rank != 0L)
    if (v %in% average) {
      # Equal weights over the full Cartesian product factor by axis.
      # Use the structural zero for a centered contrast, so cancellation
      # cannot introduce a spurious inclusion event through roundoff.
      means <- colMeans(design$contrasts[[v]])[rank[active]]
      centered <- vapply(design$terms[active], function(term) {
        design$term_contrast[[term]][[v]] %in% c("meandif", "orthonormal")
      }, logical(1))
      means[centered] <- 0
      values <- matrix(means, nrow(data), length(active), byrow = TRUE)
    } else if (is.null(design$levels[[v]])) {
      if (!.design_numeric(x)) .design_stop(paste("Expected finite numeric values for", v))
      values <- (as.double(x) - design$center[[v]]) / design$scale[[v]]
    } else {
      if (!.design_categorical(x)) .design_stop(paste("Expected categorical values for", v))
      rows <- match(as.character(x), design$levels[[v]])
      if (anyNA(rows)) {
        .design_stop(paste("Missing or unknown factor level for", v), "BayesTools_design_level")
      }
      values <- design$contrasts[[v]][rows, rank[active], drop = FALSE]
    }
    out[, active] <- out[, active, drop = FALSE] * values
  }
  if (any(!is.finite(out))) {
    .design_stop("The design matrix is outside numeric range.", "BayesTools_design_numeric")
  }
  out
}

bt_design <- function(formula, data, prefix = "mu", scale = TRUE, contrast = "meandif",
                      formula_parsing = "declared", term_contrasts = NULL, random = FALSE, weights = NULL,
                      center = scale) {

  .design_data(data)
  if (!nrow(data)) .design_stop("Training data must contain at least one row.")
  if (length(prefix) != 1L || !.design_names(prefix)) .design_stop("Invalid coefficient prefix.")
  if (!isTRUE(scale) && !isFALSE(scale)) .design_stop("'scale' must be TRUE or FALSE.")
  if (!isTRUE(center) && !isFALSE(center)) .design_stop("'center' must be TRUE or FALSE.")
  if (!is.character(formula_parsing) || length(formula_parsing) != 1L ||
      !formula_parsing %in% c("declared", "R") || !(isTRUE(random) || isFALSE(random))) {
    .design_stop("Use formula_parsing = 'declared' or 'R' and a logical random flag.")
  }
  if (!is.null(term_contrasts) && formula_parsing != "R") .design_stop("Term overrides require R parsing.")
  spec <- .design_terms(formula, data)
  input <- data[spec$variables]
  logical_axes <- names(input)[vapply(input, is.logical, logical(1))]
  logical_numeric <- if (formula_parsing == "R" && scale && !random) logical_axes else character()
  for (v in logical_numeric) input[[v]] <- as.numeric(input[[v]])
  factor_axes <- vapply(input, .design_categorical, logical(1))
  numeric_axes <- vapply(input, .design_numeric, logical(1))
  invalid <- names(input)[!(factor_axes | numeric_axes)]
  if (length(invalid)) {
    .design_stop(paste("Expected complete numeric or categorical columns:", paste(invalid, collapse = ", ")))
  }
  levels <- lapply(input[factor_axes], function(x) {
    if (formula_parsing == "R" && is.logical(x)) c("FALSE", "TRUE") else
      if (is.factor(x)) levels(x) else levels(factor(x))
  })
  for (v in names(levels)) {
    if (!length(levels[[v]]) || anyNA(levels[[v]]) || anyNA(input[[v]])) {
      .design_stop(paste("Missing or invalid factor levels for", v), "BayesTools_design_level")
    }
  }
  coding <- .design_contrasts(levels, contrast)
  if (formula_parsing == "R") {
    parsed <- .r_coding(spec, levels, coding, term_contrasts, logical_axes, random)
    codes <- parsed$codes
    term_coding <- parsed$terms
    layout <- .design_layout(spec, codes, prefix, parsed$positions)
  } else {
    codes <- Map(.design_codes, levels, coding)
    term_coding <- setNames(lapply(spec$parts, function(v) coding[intersect(v, names(coding))]), spec$labels)
    layout <- .design_layout(spec, codes, prefix)
  }
  continuous <- lapply(input[numeric_axes], as.double)
  if (is.null(weights)) {
    means <- vapply(continuous, mean, numeric(1))
    sds <- vapply(continuous, stats::sd, numeric(1))
  } else {
    if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) != nrow(data) ||
        any(!is.finite(weights) | weights < 0) || !is.finite(sum(weights)) || sum(weights) <= 0) {
      .design_stop("Supply a nonnegative frequency per training row with a finite positive sum.")
    }
    n <- sum(weights)
    keep <- weights > 0
    means <- vapply(continuous, function(x) {
      if (all(x[keep]==x[keep][1L])) return(as.numeric(x[keep][1L]))
      stats::weighted.mean(x, weights)
    }, numeric(1))
    sds <- vapply(names(continuous), function(v) {
      if (n <= 1) return(NA_real_)
      sqrt(sum(weights[keep] * (continuous[[v]][keep] - means[[v]])^2) / (n - 1))
    }, numeric(1))
  }
  if (scale && any(!is.finite(sds) | sds <= 0)) {
    invalid <- names(sds)[!is.finite(sds) | sds <= 0]
    .design_stop(paste("Cannot standardize columns without a positive finite SD:", paste(invalid, collapse = ", ")))
  }
  # The formula is descriptive. All input axes and codings are frozen here,
  # so a prediction never reads a variable from the caller's environment.
  environment(formula) <- baseenv()
  fields <- c(layout, list(formula = formula, prefix = prefix, variables = spec$variables,
    coding = formula_parsing, term_contrast = term_coding, logical_numeric = logical_numeric,
    logical_axes = logical_axes, promoted = if (formula_parsing == "R") parsed$promoted else list(),
    levels = levels, contrast = coding, contrasts = codes, means = means, sds = sds, weights = weights,
    overrides = term_contrasts, random = random, center = if (center) means else 0 * means,
    scale = if (scale) sds else stats::setNames(rep(1, length(means)), names(means)),
    version = 1L))
  fields$matrix <- .design_matrix(fields, data)
  if (formula_parsing == "R") fields$raw_column_names <- .check_r_matrix(fields, data, spec, random)
  bt_record("bt_design", fields)
}

bt_design_at <- function(design, newdata, average = character()) {

  .design_check(design)
  .design_data(newdata)
  if (!is.character(average) || anyDuplicated(average) || !all(average %in% names(design$levels))) {
    .design_stop("Only distinct declared factors can be averaged.")
  }
  .design_matrix(design, newdata, average)
}

bt_grid <- function(design, term) {

  .design_check(design)
  if (!is.character(term) || length(term) != 1L || !term %in% design$terms) {
    .design_stop("Select an exact term from the design.")
  }
  if (!length(design$variables)) return(data.frame(row.names = 1L))
  vary <- stats::setNames(design$columns[match(term, design$terms), ] > 0L, design$variables)
  settings <- lapply(design$variables, function(v) {
    levels <- design$levels[[v]]
    if (!is.null(levels)) {
      return(factor(if (vary[[v]]) levels else levels[1L], levels = levels))
    }
    reference <- design$means[[v]]
    if (!vary[[v]]) return(reference)
    values <- reference + c(-1, 0, 1) * design$sds[[v]]
    if (any(!is.finite(values)) || anyDuplicated(values)) {
      .design_stop(paste("Cannot construct distinct numeric reference settings for", v),
                   "BayesTools_design_numeric")
    }
    values
  })
  names(settings) <- design$variables
  expand.grid(settings, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

# Translate one standardized coordinate into a raw variable and a constant.
# The constant multiplies the remaining axes of the product. A complete
# independent factor spans a missing direction by its sum of level indicators.
.design_shift_rows <- function(design, target, keys, id) {

  lower <- match(paste(target, collapse = ","), keys)
  if (!is.na(lower)) return(lower)
  candidates <- list()
  for (v in names(design$contrast)[design$contrast %in% c("independent", "cumulative_levels")]) {
    if (target[[v]] != 0L) next
    basis <- if (design$contrast[[v]] == "cumulative_levels") 1L else seq_along(design$levels[[v]])
    rows <- vapply(basis, function(i) {
      cell <- target
      cell[[v]] <- i
      match(paste(cell, collapse = ","), keys)
    }, integer(1))
    if (!anyNA(rows)) candidates[[v]] <- rows
  }
  # A constant offset can always be reported as a derived intercept,
  # without introducing an extra stochastic dimension into the fit.
  if (!length(candidates) && !any(target != 0L)) return(integer())
  if (length(candidates) != 1L) {
    .design_stop(paste0("No unique lower-order term for the centering shift of '", id,
                        "'. Include its missing lower-order terms or fit without centering."),
                 "BayesTools_design_basis_unavailable")
  }
  candidates[[1L]]
}

bt_basis <- function(design) {

  .design_check(design)
  map <- diag(length(design$ids))
  dimnames(map) <- list(design$ids, design$ids)
  if (!length(design$center)) return(map)
  induced <- numeric(length(design$ids))
  keys <- apply(design$columns, 1L, paste, collapse = ",")
  # Updating one axis at a time propagates its shifts into every lower
  # product, including the intercept of an interaction of numeric slopes.
  for (v in names(design$center)) {
    active <- which(design$columns[, v] != 0L)
    map[active, ] <- map[active, , drop = FALSE] / design$scale[[v]]
    if (design$center[[v]] == 0) next
    for (j in active) {
      target <- stats::setNames(design$columns[j, ], design$variables)
      target[[v]] <- 0L
      if (design$coding == "R") {
        expansion <- .r_shift(design, target)
        rows <- expansion$rows
      } else rows <- .design_shift_rows(design, target, keys, design$ids[j])
      shift <- design$center[[v]] * map[j, ]
      if (!length(rows)) {
        induced <- induced - shift
      } else if (design$coding == "R") {
        map[rows, ] <- map[rows, , drop = FALSE] - outer(expansion$weights, shift)
      } else {
        map[rows, ] <- sweep(map[rows, , drop = FALSE], 2L, shift, "-")
      }
    }
  }
  if (any(induced != 0)) {
    id <- paste0(design$prefix, "_intercept")
    if (id %in% design$ids) .design_stop("A moderator name collides with the induced intercept.")
    map <- rbind(map, induced)
    rownames(map)[nrow(map)] <- id
  }
  if (any(!is.finite(map)) || any(diag(map) == 0)) {
    .design_stop("The coefficient map is outside numeric range.", "BayesTools_design_numeric")
  }
  map
}

# Centering an interaction shifts the coefficients of its lower-order terms.
# The design in original units has columns for those that the formula omits, so
# that the map keeps the linear predictor. The fitted model is unchanged.
bt_original_design <- function(design, data) {

  .design_check(design)
  contrast <- if (length(design$contrast)) design$contrast else "meandif"
  data[design$logical_numeric] <- lapply(data[design$logical_numeric], as.numeric)
  build <- function(formula, scale, center) {
    overrides <- design$overrides
    if (length(overrides)) {
      # The formula can order the variables of an interaction in another way.
      key <- function(labels) vapply(strsplit(labels, ":", fixed = TRUE), function(x) paste(sort(x), collapse = ":"), "")
      labels <- attr(stats::terms(formula, data = data), "term.labels")
      names(overrides) <- labels[match(key(names(overrides)), key(labels))]
    }
    bt_design(formula, data, design$prefix, scale = scale, contrast = contrast, formula_parsing = design$coding,
              term_contrasts = overrides, random = design$random, weights = design$weights, center = center)
  }
  source <- design
  basis <- tryCatch(bt_basis(design), BayesTools_design_basis_unavailable = function(e) NULL)
  if (is.null(basis) || nrow(basis) > ncol(basis)) {
    columns <- design$columns[, design$variables, drop = FALSE]
    parts <- unique(lapply(seq_len(nrow(columns)), function(j) design$variables[columns[j, ] != 0L]))
    for (v in names(design$center)[design$center != 0]) {
      parts <- unique(c(parts, lapply(Filter(function(part) v %in% part, parts), setdiff, v)))
    }
    terms <- lapply(parts[lengths(parts) > 0L], function(part) Reduce(function(a, b) call(":", a, b), lapply(part, as.name)))
    formula <- Reduce(function(a, b) call("+", a, b), terms, as.numeric(any(lengths(parts) == 0L)))
    source <- build(stats::as.formula(call("~", formula)), any(design$scale != 1), TRUE)
    if (design$coding == "R") {
      # A term can have other contrasts once its lower-order terms are there.
      express <- vapply(seq_len(nrow(columns)), function(j) {
        expansion <- .r_shift(source, stats::setNames(columns[j, ], design$variables), design$contrasts)
        replace(numeric(length(source$ids)), expansion$rows, expansion$weights)
      }, numeric(length(source$ids)))
      basis <- bt_basis(source) %*% matrix(express, length(source$ids))
    } else {
      keys <- function(x) apply(x[, design$variables, drop = FALSE], 1L, paste, collapse = ",")
      basis <- bt_basis(source)[, match(keys(columns), keys(source$columns)), drop = FALSE]
    }
    colnames(basis) <- design$ids
  }
  original <- build(source$formula, FALSE, FALSE)
  # A completed basis is a new one of these data, with their centers and levels.
  same <- function(field, built) isTRUE(all.equal(design[[field]], built[[field]][names(design[[field]])], tolerance = 1e-8))
  if (nrow(original$matrix) != nrow(design$matrix) ||
      !same("levels", original) || !same("center", source) || !same("scale", source) ||
      !isTRUE(all.equal(unname(original$matrix %*% basis), unname(design$matrix), tolerance = 1e-8))) {
    .design_stop("Supply the training data of the design.")
  }
  if (length(design$logical_numeric)) {
    # New data can have these predictors as logical values, too.
    fields <- as.list.environment(original)
    fields$logical_numeric <- design$logical_numeric
    original <- bt_record("bt_design", fields)
  }
  list(design = original, basis = basis)
}
