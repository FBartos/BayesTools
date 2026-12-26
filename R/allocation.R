# Compile random_variance_allocation() declarations. The recursion gives every
# SD of a random-effect block one expression. A parent has one consumer and a
# block has one owner. Gates apply after the split of their node.
.allocation_stop <- function(...) .model_stop(paste0(...), "BayesTools_allocation_error")

.allocation_weights <- function(law, labels) {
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

bt_variance_allocation <- function(program, allocations, blocks, root) {
  if (inherits(allocations, "bt_allocation")) allocations <- list(allocations)
  if (!is.list(allocations) || !length(allocations) || !all(vapply(allocations, inherits, NA, "bt_allocation"))) {
    .allocation_stop("Use random_variance_allocation() to declare a split.")
  }
  names(allocations) <- vapply(allocations, function(d) d$name, "")
  if (anyDuplicated(names(allocations))) .allocation_stop("Each allocation needs a unique name.")
  if (!inherits(program, "bt_program") || !is.function(root)) .allocation_stop("Supply a program and the function of the root SDs.")
  if (!is.list(blocks) || !.valid_ids(names(blocks)) || !all(vapply(blocks, function(x) is.character(x) && length(x) && !anyNA(x), NA))) {
    .allocation_stop("Name every block and give the labels of its SDs.")
  }
  owned <- list()
  visited <- character()
  # The coordinates follow those of earlier declarations of the program.
  taken <- grep("^alloc[0-9]+(sd|part|gate)", names(program$priors), value = TRUE)
  taken <- max(0L, as.integer(sub("^alloc([0-9]+).*$", "\\1", taken)))
  bind <- function(key, sources, path) {
    if (!is.null(owned[[key]])) .allocation_stop("The SD of ", key, " has multiple owners.")
    owned[[key]] <<- list(sources = sources, path = path)
  }
  walk <- function(node, parent = NULL, path = character()) {
    if (node$name %in% visited) .allocation_stop("Cycle in variance allocations.")
    visited <<- c(visited, node$name)
    prefix <- paste0("alloc", taken + length(visited))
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
      axes <- blocks[[terms[[1L]]]]
      children <- unique(axes)
      if (length(children) < 2L) .allocation_stop("An SD-component split needs at least two SDs.")
    }
    if (anyNA(children) || any(!nzchar(children)) || anyDuplicated(children)) .allocation_stop("Name each allocation child once.")
    inclusion <- node$inclusion
    if (!is.null(inclusion) && (!is.list(inclusion) || !length(inclusion) || is.null(names(inclusion)) ||
                                anyDuplicated(names(inclusion)) || !all(names(inclusion) %in% children))) {
      .allocation_stop("Name inclusion by the allocation's component labels.")
    }
    if (length(children) == 1L && (!length(inclusion) || !is.null(node$weights))) {
      .allocation_stop("A one-component allocation needs a gate and no simplex.")
    }
    fractions <- program$partition(children, .allocation_weights(node$weights, children), paste0(prefix, "part"))
    display <- if (is.null(node$component_names)) children else node$component_names
    if (!is.character(display) || length(display) != length(children) || anyNA(display) || anyDuplicated(display) ||
        length(node$display_name) != 1L || !is.character(node$display_name)) .allocation_stop("Check the allocation's public labels.")
    gates <- stats::setNames(rep("", length(children)), children)
    for (id in names(inclusion)) {
      i <- match(id, children)
      probability <- bt_gate_mean(inclusion[[id]])
      if (!(probability > 0 && probability < 1)) .allocation_stop("Use a gate strictly between zero and one.")
      label <- paste(c(node$display_name, display[i])[nzchar(c(node$display_name, display[i]))], collapse = ": ")
      if (!nzchar(label)) .allocation_stop("An allocation gate needs a public name.")
      gates[id] <- label
      indicator <- program$primitive(paste0(prefix, "gate", i), prior("point", list(1)), probability, label)
      fractions[id] <- program$define(paste(fractions[id], "*", indicator))
    }
    denominator <- "1"
    if (length(inclusion) && node$gate_action == "redistribute") {
      # The sum can be tiny. Count the open components to find an empty model.
      denominator <- paste(fractions, collapse = " + ")
      if (all(nzchar(gates))) {
        denominator <- paste0(denominator, " + equals(", paste0(prefix, "gate", seq_along(children), collapse = " + "), ",0)")
      }
      denominator <- program$define(denominator)
    }
    multiplier <- if (node$scale == "mean_variance") length(children) else 1L
    parts <- lapply(fractions, function(weight) {
      share <- sprintf("sqrt(%d * %s / %s)", multiplier, weight, denominator)
      part <- parent
      part$node <- program$define(paste(parent$node, "*", share))
      if (!is.null(parent$relative)) part$relative <- program$define(paste(parent$relative, "*", share))
      part
    })
    if (within) return(bind(terms[[1L]], unname(parts[axes]), path))
    for (i in seq_along(terms)) {
      child <- children[i]
      key <- terms[[i]]
      next_path <- if (nzchar(gates[[child]])) c(path, gates[[child]]) else path
      nested <- Filter(function(d) identical(d$parent$name, node$name) && identical(d$parent$component, child), allocations)
      if (length(nested) > 1L) .allocation_stop("One consumer per allocation component is required.")
      if (length(nested)) {
        walk(nested[[1L]], parts[[child]], next_path)
      } else {
        if (!key %in% names(blocks)) .allocation_stop("Unknown allocation block ", key, ".")
        axes <- blocks[[key]]
        if (length(unique(axes)) > 1L) .allocation_stop("Use an sd_component split to allocate ", key, ".")
        bind(key, rep(list(parts[[child]]), length(axes)), next_path)
      }
    }
  }
  for (node in Filter(function(d) is.null(d$parent), allocations)) walk(node)
  if (!setequal(visited, names(allocations))) .allocation_stop("Unresolved parent or cycle in variance allocations.")
  owned
}
