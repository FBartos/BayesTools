# Compile random_variance_allocation() declarations. The recursion gives every
# SD of a random-effect block one expression. A parent has one consumer and a
# block has one owner. Gates apply after the split of their node.
.allocation_stop <- function(...) .model_stop(paste0(...), "BayesTools_allocation_error")

# See bt_variance_allocation() for the model and derivation.
#' @rdname bt_variance_allocation
#' @order 3
bt_allocation_weights <- function(law, labels) {
  if (is.null(law)) return(rep(1, length(labels)))
  if (inherits(law, "bt_dirichlet")) law <- law$parameters$alpha
  if (!is.numeric(law) || !length(law) || any(!is.finite(law) | law <= 0)) {
    .allocation_stop("Supply positive concentrations for the allocation children.")
  }
  if (!is.null(names(law))) {
    if (anyDuplicated(names(law)) || !setequal(names(law), labels)) .allocation_stop("Allocation weight labels do not match.")
    law <- unname(law[labels])
  }
  if (length(law) == 1L) law <- rep(law, length(labels))
  if (length(law) != length(labels)) .allocation_stop("Use one weight per allocation child.")
  law
}

# The tree of the declarations: every split in the order of its visit, with its
# checked children, concentrations and inclusion probabilities. A child has the
# index of the split that divides it further, or is a block.
# See bt_variance_allocation() for the model and derivation.
#' @rdname bt_variance_allocation
#' @order 2
bt_allocation_tree <- function(allocations, blocks) {
  if (inherits(allocations, "bt_allocation")) allocations <- list(allocations)
  if (!is.list(allocations) || !length(allocations) || !all(vapply(allocations, inherits, NA, "bt_allocation"))) {
    .allocation_stop("Use random_variance_allocation() to declare a split.")
  }
  names(allocations) <- vapply(allocations, function(d) d$name, "")
  if (anyDuplicated(names(allocations))) .allocation_stop("Each allocation needs a unique name.")
  if (!is.list(blocks) || !.valid_ids(names(blocks)) || !all(vapply(blocks, function(x) is.character(x) && length(x) && !anyNA(x), NA))) {
    .allocation_stop("Name every block and give the labels of its SDs.")
  }
  splits <- list()
  owned <- character()
  visit <- function(node, parent = 0L) {
    if (node$name %in% vapply(splits, function(x) x$node$name, "")) .allocation_stop("Cycle in variance allocations.")
    terms <- if (is.null(node$terms)) names(blocks) else node$terms
    if (!is.character(terms) || !length(terms) || anyNA(terms) || anyDuplicated(terms)) {
      .allocation_stop("Use distinct named allocation children.")
    }
    children <- if (is.null(names(terms))) terms else names(terms)
    within <- node$target == "sd_component"
    if (within) {
      if (length(terms) != 1L || !terms[[1L]] %in% names(blocks) || !is.null(node$inclusion) || node$gate_action != "remove") {
        .allocation_stop("An SD-component split needs a single ungated block.")
      }
      children <- unique(blocks[[terms[[1L]]]])
      if (length(children) < 2L) .allocation_stop("An SD-component split needs at least two SDs.")
    }
    if (anyNA(children) || any(!nzchar(children)) || anyDuplicated(children)) .allocation_stop("Name each allocation child once.")
    inclusion <- node$inclusion
    if (!is.null(inclusion) && (!is.list(inclusion) || !length(inclusion) || is.null(names(inclusion)) ||
                                anyDuplicated(names(inclusion)) || !all(names(inclusion) %in% children))) {
      .allocation_stop("Name inclusion by the allocation's component labels.")
    }
    probability <- tryCatch(vapply(inclusion, bt_gate_mean, 0), BayesTools_law_error = function(e) .allocation_stop(conditionMessage(e)))
    if (any(!(probability > 0 & probability < 1))) .allocation_stop("Use a gate strictly between zero and one.")
    k <- length(splits) + 1L
    splits[[k]] <<- list(node = node, parent = parent, terms = unname(terms), children = children, within = within,
                         weights = bt_allocation_weights(node$weights, children), inclusion = probability,
                         multiplier = if (node$scale == "mean_variance") length(children) else 1,
                         split = integer(length(children)))
    own <- function(key) {
      if (key %in% owned) .allocation_stop("The SD of ", key, " has multiple owners.")
      owned <<- c(owned, key)
    }
    if (within) return(own(terms[[1L]]))
    for (i in seq_along(terms)) {
      nested <- Filter(function(d) identical(d$parent$name, node$name) && identical(d$parent$component, children[i]), allocations)
      if (length(nested) > 1L) .allocation_stop("One consumer per allocation component is required.")
      if (length(nested)) {
        splits[[k]]$split[i] <<- length(splits) + 1L
        visit(nested[[1L]], k)
      } else {
        key <- terms[[i]]
        if (!key %in% names(blocks)) .allocation_stop("Unknown allocation block ", key, ".")
        if (length(unique(blocks[[key]])) > 1L) .allocation_stop("Use an sd_component split to allocate ", key, ".")
        own(key)
      }
    }
  }
  for (node in Filter(function(d) is.null(d$parent), allocations)) visit(node)
  if (length(splits) != length(allocations)) .allocation_stop("Unresolved parent or cycle in variance allocations.")
  splits
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Nested allocations of random-effect variance
#'
#' Writes child SDs into a `bt_program()` from `random_variance_allocation()` declarations.
#'
#' @section Model and estimand of the variance passed to a child:
#' At each split, conditional on the incoming SD \eqn{T}, draw independent
#' Dirichlet fractions across splits, \eqn{P\sim\mathrm{Dirichlet}(\alpha)}
#' within this split. Write \eqn{G_i} for a child's Bernoulli gate, one for an
#' ungated child. The split allocates \eqn{mT^2} before exclusion, where
#' \eqn{m=1} preserves total variance and \eqn{m=K} preserves mean variance
#' over the \eqn{K} declared children. Removal discards a closed child's share.
#' Redistribution preserves the whole amount whenever any child is open.
#'
#' @section Derivation:
#' 1. `bt_allocation_tree()` counts blocks or distinct SD labels as
#'    `children`, sets `multiplier` to \eqn{m} and obtains \eqn{\alpha} in this
#'    order from `bt_allocation_weights()` (default one each).
#'    `bt_gate_mean()` integrates each gate's own rate for the independent
#'    reference law. A joint prior can change its inclusion probability.
#' 2. `walk` forms `fractions` \eqn{F_i=G_iP_i} using the partition of
#'    `bt_program()`. For redistribution, conditional on a nonempty open
#'    set, dividing the open Gamma amounts by their own sum leaves a
#'    Dirichlet law with just their shapes. Thus `denominator` is
#'    \deqn{D=1\ \text{for removal},\qquad D=\sum_i F_i+\mathbf{1}_{\sum_i G_i=0}\ \text{for redistribution}.}
#' 3. The child variance is \eqn{T^2mF_i/D}. Multiply both `node` and any
#'    `relative` SD by `share` \eqn{=\sqrt{mF_i/D}}. Recursion multiplies
#'    these factors along the path. Repeated labels read the same SD.
#'
#' @section What must not change:
#' Count the original children for the mean. Test for an empty split by
#' gate count. Keep the entire ancestor gate path even when a child splits again.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-allocation.R`
#' * `tests/testthat/test-maths-t3.R`
#'
#' @param program Destination for the primitive and derived quantities.
#' @param allocations One or more splits.
#' @param blocks SD labels by block in coefficient order.
#' @param root Function declaring the incoming SD and its dependencies.
#' @return SD sources and required gates by block.
#' @name bt_variance_allocation
#' @noRd
NULL

#' Compile an allocation of random-effect variance
#'
#' Adds the shares, gates and SDs of [random_variance_allocation()]
#' declarations to a [bt_program()], including nested splits.
#'
#' @param program a [bt_program()], which receives the coordinates.
#' @param allocations one declaration or a list of them.
#' @param blocks named list with a character vector for every block of random effects: the
#'   labels of the SDs of its coefficients. Coefficients with one label share their SD.
#' @param root function of a declaration without a parent and of a free coordinate name.
#'   It adds the SD that the declaration divides to the program and returns a list with its
#'   `node`, the name of a node, optionally `relative`, the name of the SD in units of another
#'   parameter or a positive number, and
#'   `path`, the labels of the gates that it depends on. All parts of this SD keep any
#'   other elements of the list.
#' @param law `NULL` for concentrations of one, a Dirichlet prior or its positive
#'   concentrations, one or one per child, optionally named.
#' @param labels the children of a split.
#'
#' @returns A named list with an element for every allocated block: `sources`, a list like
#' that of `root` for the SD of every coefficient, and `path`, the labels of all gates
#' that have to be open for the block to vary. Declarations that do not form a tree raise a
#' `BayesTools_allocation_error`.
#'
#' `bt_allocation_tree` checks the declarations without a program and returns the splits
#' in the order of their visit. Each has its declaration `node`, the index of its
#' `parent` or 0, the `children` with their `terms`, concentrations `weights` and
#' prior `inclusion` probabilities of the gated ones, the `multiplier` of the variance,
#' whether it divides the SDs `within` a block, and in `split` the index of the split
#' that divides each child further, or 0. `bt_allocation_weights` returns the
#' concentrations in the order of the labels. Only `bt_variance_allocation` checks
#' the public labels and that a split with one component has a gate.
#'
#' @seealso [bt_r2_budget()] for a budget of fixed and random effects.
#'
#' @examples
#' program <- bt_program()
#' split <- random_variance_allocation("total", c("study", "lab"),
#'   sd = prior("normal", list(0, 1), list(0, Inf)), inclusion = list(lab = .5))
#' parts <- bt_variance_allocation(program, split, list(study = "sd", lab = "sd"),
#'   function(node, id) list(node = program$primitive(id, node$sd)))
#' parts$lab$path
#' names(program$priors)
#' @rdname bt_variance_allocation
#' @order 1
bt_variance_allocation <- function(program, allocations, blocks, root) {
  if (!inherits(program, "bt_program") || !is.function(root)) .allocation_stop("Supply a program and the function of the root SDs.")
  tree <- bt_allocation_tree(allocations, blocks)
  owned <- list()
  # The coordinates follow those of earlier declarations of the program.
  taken <- grep("^alloc[0-9]+(sd|part|gate)", names(program$priors), value = TRUE)
  taken <- max(0L, as.integer(sub("^alloc([0-9]+).*$", "\\1", taken)))
  walk <- function(k, parent = NULL, path = character()) {
    split <- tree[[k]]
    node <- split$node
    children <- split$children
    prefix <- paste0("alloc", taken + k)
    if (is.null(parent)) {
      parent <- root(node, paste0(prefix, "sd"))
      named <- function(x) {
        is.character(x) && length(x) == 1L && grepl("^[[:alpha:]][[:alnum:]_.]*(\\[[0-9]+(, *[0-9]+)*\\])?$", x) && !x %in% c("Inf", "NaN", "NA")
      }
      relative <- if (is.list(parent)) parent$relative
      # The relative SD can be a positive number as well.
      number <- if (length(relative) == 1L && !named(relative)) suppressWarnings(as.numeric(relative))
      if (!is.list(parent) || !named(parent$node) ||
          !(is.null(relative) || named(relative) || (length(number) && is.finite(number) && number > 0))) {
        .allocation_stop("Supply an SD for ", node$name, ". The function of the root SDs returns a list with the name of its node.")
      }
      if (length(number)) parent$relative <- .program_scalar(number)
      path <- as.character(parent$path)
      parent$path <- NULL
    }
    if (length(children) == 1L && (!length(split$inclusion) || !is.null(node$weights))) {
      .allocation_stop("A one-component allocation needs a gate and no simplex.")
    }
    fractions <- program$partition(children, split$weights, paste0(prefix, "part"))
    display <- if (is.null(node$component_names)) children else node$component_names
    if (!is.character(display) || length(display) != length(children) || anyNA(display) || anyDuplicated(display) ||
        length(node$display_name) != 1L || !is.character(node$display_name)) .allocation_stop("Check the allocation's public labels.")
    gates <- stats::setNames(rep("", length(children)), children)
    for (id in names(split$inclusion)) {
      i <- match(id, children)
      label <- paste(c(node$display_name, display[i])[nzchar(c(node$display_name, display[i]))], collapse = ": ")
      if (!nzchar(label)) .allocation_stop("An allocation gate needs a public name.")
      gates[id] <- label
      indicator <- program$primitive(paste0(prefix, "gate", i), prior("point", list(1)), split$inclusion[[id]], label)
      fractions[id] <- program$define(paste(fractions[id], "*", indicator))
    }
    denominator <- "1"
    if (length(split$inclusion) && node$gate_action == "redistribute") {
      # The sum can be tiny. Count the open components to find an empty model.
      denominator <- paste(fractions, collapse = " + ")
      if (all(nzchar(gates))) {
        denominator <- paste0(denominator, " + equals(", paste0(prefix, "gate", seq_along(children), collapse = " + "), ",0)")
      }
      denominator <- program$define(denominator)
    }
    parts <- lapply(fractions, function(weight) {
      share <- sprintf("sqrt(%d * %s / %s)", split$multiplier, weight, denominator)
      part <- parent
      part$node <- program$define(paste(parent$node, "*", share))
      if (!is.null(parent$relative)) part$relative <- program$define(paste(parent$relative, "*", share))
      part
    })
    if (split$within) {
      key <- split$terms
      owned[[key]] <<- list(sources = unname(parts[blocks[[key]]]), path = path)
      return()
    }
    for (i in seq_along(children)) {
      child <- children[i]
      next_path <- if (nzchar(gates[[child]])) c(path, gates[[child]]) else path
      if (split$split[i]) walk(split$split[i], parts[[child]], next_path) else {
        key <- split$terms[i]
        owned[[key]] <<- list(sources = rep(list(parts[[child]]), length(blocks[[key]])), path = next_path)
      }
    }
  }
  for (k in seq_along(tree)) if (!tree[[k]]$parent) walk(k)
  owned
}
