# Certification cases: deeper numerical verification outside the routine lanes
# and outside `all`. A case is the file test-certification-<case>.R, gated by
# skip_if_not_test_profile("certification"); it may fit models live.
# `tools/test-profile.R certification` runs each case in its own R process and,
# after a clean pass (no failure, error, warning, or skip), writes a marker
# holding the case's key (bayestools_certification_key()). A case whose key
# matches its marker is current and runs again only when requested by name or
# with --all. 'native' marks a case that runs JAGS, whose key includes the
# native sources and the JAGS version; a case that reaches a package function
# calling a native routine includes the native sources without it.
# 'references' names directories (relative to tests/) of reference baselines
# or independent model programs used by a case; their files enter its key.
bayestools_certification_cases <- function() {
  list(
    `allocation-gate-action` = list(
      description = "Redistributing variance allocations: JAGS monitors against the R reconstruction, prior-only fits against the enumerated multiplier law, and inclusion Bayes factors against quadrature.",
      native      = TRUE
    ),
    `count-marginal-likelihood` = list(
      description = "Bridge-sampling log marginal likelihoods of Poisson and negative-binomial GLMMs against a quadrature and importance-sampling reference.",
      native      = TRUE
    ),
    `density-kernels` = list(
      description = "Expensive reference sweeps of prior densities, ordinates, region grids, and quantile estimators moved out of the unit lane.",
      native      = FALSE
    ),
    `finite-readout` = list(
      description = "Finite indicator traces against stock JAGS chains and analytic probabilities at the actual sampler update.",
      native      = TRUE
    ),
    `fit-assertions` = list(
      description = "Live-fit assertions of the post-fit interface, run when the code they reach changes.",
      native      = TRUE
    ),
    `hypothesis-bayes-factors` = list(
      description = "Point and region Bayes factors of hypothesis_BF() against a conjugate posterior.",
      native      = TRUE
    ),
    `hypothesis-R2-levels` = list(
      description = "Exact laws of contrasts of R-squared budget factor levels (an interaction, a budget with a random intercept) against independent JAGS prior references.",
      native      = TRUE
    ),
    `jeffreys-priors` = list(
      description = "The improper Jeffreys distributions of the JAGS module: log densities, closed-form normal-model posterior quantiles, and the errors of nodes JAGS would draw from them.",
      native      = TRUE
    ),
    `jeffreys-interface` = list(
      description = "The R interface of the improper Jeffreys priors: closed-form posterior quantiles and marginal likelihood through JAGS_fit() and JAGS_bridgesampling(), BayesFactor's JZS Bayes factor, refused comparisons, a standardized formula intercept, and exact rescaling.",
      native      = TRUE
    ),
    `marginal-likelihood` = list(
      description = "Bridge-sampling log marginal likelihoods of Gaussian models against exact integrals.",
      native      = TRUE
    ),
    `model-averaging` = list(
      description = "Model probabilities, inclusion Bayes factors, and averaged posteriors against exact enumeration.",
      native      = TRUE
    ),
    `nested-weights` = list(
      description = "Shared cumulative selection weights and all finite label odds against analytic checks.",
      native      = TRUE
    ),
    predictions = list(
      description = "Fixed, conditional, and marginal predictions of JAGS_predict_formula() against the exact Gaussian posterior.",
      native      = TRUE
    ),
    `regularized-priors` = list(
      description = "Shrinkage posteriors, log marginal likelihoods and Bayes factors against Stan and an exact Gaussian ridge reference.",
      native      = TRUE,
      references  = "scenarios/stan"
    ),
    `R2-budget-priors` = list(
      description = "Bridge-sampling Bayes factors of R-squared budget priors in balanced designs against independent quadrature, node parity, predictions, and model averaging.",
      native      = TRUE
    ),
    `R2-dilution` = list(
      description = "Diluted R-squared budget gates in live fits: prior-only joint tables and Bayes factors, duplicate-chain connectivity, the bridge-sampling model average, and an exact alias at one million rows.",
      native      = TRUE
    ),
    `R2-dilution-large` = list(
      description = "Active-Gram dilution with more than 12 gates: spike laws, repeated block indices, and posterior-only access.",
      native      = TRUE
    ),
    `formula-inclusion` = list(
      description = "Joint formula gates with polynomial slabs, mixture labels and protected R-squared spikes.",
      native      = TRUE
    ),
    `R2-gate-action` = list(
      description = "Configuration probabilities of a gated three-term R-squared budget against bridge-sampled single-model fits under both gate actions.",
      native      = TRUE
    ),
    `R2-orbit` = list(
      description = "The orbit sampler of the full-model R-squared (rule 'r2_orbit' of sampler_policy = 'default'): prior-only laws of the total, the configurations and the realized R-squared against quadrature, a Gaussian model and a model reading the full-model R-squared against the fit without a policy with a Rao-Blackwell check, the policy record through extension, parallel workers, conditional and marginal bridge sampling and the draw rebuilds, a caller's block, and the factory's declines.",
      native      = TRUE
    ),
    `R2-random-gates` = list(
      description = "R-squared budgets with random gates against all eight bridge-sampled configurations and the induced LKJ marginal of a block with a closed slope.",
      native      = TRUE
    ),
    `R2-random-laws` = list(
      description = "Point hypotheses of mixed R-squared budgets against independently integrated marginal likelihoods.",
      native      = TRUE
    ),
    `R2-total-law` = list(
      description = "The realized R-squared of gated, spiked, partial, shared-rate and diluted R-squared budgets under gate_action = 'remove': prior-only fits against its law, and interval and point Bayes factors against an independent simulation of the prior.",
      native      = TRUE
    ),
    `R2-structured` = list(
      description = "A structured random-effect R-squared budget against an independent compound-symmetric precision matrix in JAGS.",
      native      = TRUE
    ),
    `R2-weights` = list(
      description = "R-squared budgets over row weights in live fits: prior draws and posteriors of integer weights against the expanded rows, a bridge-sampling Bayes factor of a weighted regression against independent quadrature, and binomial counts with trials against the same data as 0/1 rows.",
      native      = TRUE
    ),
    `shared-g` = list(
      description = "Shared g regression priors against fixed-g and hyper-g formulas and BayesFactor's enumeration of attitude.",
      native      = TRUE
    ),
    `sampler-policy` = list(
      description = "Sampler policies of JAGS_fit() in seeded live fits: 'default' and 'jags' against the fits without a policy or without sampler declarations, the mean-centering rule against explicit mean-centering, and the record through saving, extension and the bridge-sampling rebuild.",
      native      = TRUE
    ),
    `savage-dickey-ordinates` = list(
      description = "Savage-Dickey Bayes factors at nulls away from the posterior mode against exact conjugate ordinates.",
      native      = TRUE
    ),
    `scaled-priors` = list(
      description = "Bayes factors of coefficient priors scaled by the residual SD against exact two-dimensional integrals.",
      native      = TRUE
    ),
    `shared-formula-nodes` = list(
      description = "Formulas sharing a random-effect SD source (a coefficient of another formula, a model parameter of two formulas): posteriors against hand-written JAGS models and quadrature, and bridge-sampling marginal likelihoods against exact integrals.",
      native      = TRUE
    ),
    source = list(
      description = "Retained iterations, terminal states and posterior moments of a sealed two-chain fit against a conjugate normal model.",
      native      = TRUE
    ),
    `simplex-priors` = list(
      description = "Bridge-sampling log marginal likelihoods with Dirichlet priors against closed forms.",
      native      = TRUE
    )
  )
}

# The limit of one case's process, in seconds.
bayestools_certification_timeout <- 3600

bayestools_certification_file <- function(case, test_dir = testthat::test_path()) {
  file.path(test_dir, paste0("test-certification-", case, ".R"))
}

bayestools_certification_marker_file <- function(case,
                                                 test_files_dir = Sys.getenv("BAYESTOOLS_TEST_FILES_DIR")) {
  if (!nzchar(test_files_dir)) {
    stop("BAYESTOOLS_TEST_FILES_DIR must name the test cache directory.", call. = FALSE)
  }
  file.path(test_files_dir, "certification", paste0(case, ".txt"))
}

# The functions of the test helpers that 'references' (of the case file)
# reach: the closure under the names their code uses. Test code resolves a
# name to a helper before the package, so a helper that masks a package
# function stands for it. A helper is a function of 'helper_env' not enclosed
# by the package namespace: devtools::test() sources the helpers into the
# attached package environment, which also holds copies of the package's
# functions.
.bayestools_certification_helper_closure <- function(references, helper_env,
                                                     namespace = asNamespace("BayesTools")) {
  helper_names <- Filter(function(name) {
    value <- get(name, envir = helper_env, inherits = FALSE)
    is.function(value) && !identical(environment(value), namespace)
  }, ls(helper_env, all.names = TRUE))

  reached  <- character()
  used     <- references$used
  strings  <- references$strings
  pending  <- intersect(used, helper_names)
  while (length(pending) > 0L) {
    reached <- c(reached, pending)
    found   <- lapply(pending, function(name) {
      .test_cache_code_references(get(name, envir = helper_env, inherits = FALSE))
    })
    new_used <- unlist(lapply(found, `[[`, "used"))
    used     <- union(used, new_used)
    strings  <- union(strings, unlist(lapply(found, `[[`, "strings")))
    pending  <- setdiff(intersect(new_used, helper_names), reached)
  }

  list(helpers = sort(unique(reached), method = "radix"), used = used, strings = strings)
}

# The key of a certification case, as named hashes: the case file; the test
# helper functions and the package objects (.test_cache_reached_package_objects())
# that its code and the package's load hooks (which every run executes)
# reach; the package DESCRIPTION without its version
# (.test_cache_description_md5()); the R version; and, for a case that runs
# JAGS or reaches a package function that calls a native routine, the native
# sources (and, for JAGS, its version); and the reviewed baselines in its
# reference directories (a directory without any is keyed as missing).
# 'helper_env' holds the test helpers as testthat sources them.
bayestools_certification_key <- function(case, helper_env,
                                         test_dir = testthat::test_path(),
                                         namespace = asNamespace("BayesTools"),
                                         cases = bayestools_certification_cases()) {
  if (!case %in% names(cases)) {
    stop("Unknown certification case: ", case, call. = FALSE)
  }
  case_file <- bayestools_certification_file(case, test_dir)
  if (!file.exists(case_file)) {
    stop("The certification case '", case, "' has no file ", basename(case_file), ".", call. = FALSE)
  }

  references <- .test_cache_code_references(parse(case_file, keep.source = FALSE, encoding = "UTF-8"))
  closure    <- .bayestools_certification_helper_closure(references, helper_env, namespace)
  roots      <- c(setdiff(closure$used, closure$helpers), ".onLoad", ".onAttach")
  reached    <- .test_cache_reached_package_objects(roots, closure$strings, namespace)

  helper_hashes <- vapply(closure$helpers, function(name) {
    .test_cache_object_hash(get(name, envir = helper_env, inherits = FALSE))
  }, character(1))
  package_objects <- lapply(reached, get, envir = namespace, inherits = FALSE)
  package_hashes  <- vapply(package_objects, .test_cache_object_hash, character(1))
  package_prefix  <- ifelse(vapply(package_objects, is.function, logical(1)), "package_fn_", "package_obj_")

  key <- c(
    case_file   = .test_cache_file_md5(case_file),
    description = .test_cache_description_md5(file.path(test_dir, "..", "..", "DESCRIPTION")),
    r_version   = R.version.string,
    stats::setNames(helper_hashes, paste0("helper_fn_", closure$helpers)),
    stats::setNames(package_hashes, paste0(package_prefix, reached))
  )
  runs_jags    <- isTRUE(cases[[case]]$native)
  calls_native <- any(vapply(package_objects, function(object) {
    is.function(object) && any(c(".Call", ".External") %in% all.names(body(object)))
  }, logical(1)))
  if (runs_jags || calls_native) {
    native_files <- .test_cache_package_src_files(
      files    = c("Makevars", "Makevars.win", "Makevars.common"),
      patterns = "\\.(c|cc|h)$"
    )
    key <- c(
      key,
      if (runs_jags) c(jags_version = as.character(rjags::jags.version()),
                       rjags_version = as.character(utils::packageVersion("rjags"))),
      vapply(native_files, .test_cache_file_md5, character(1))
    )
  }
  for (directory in cases[[case]]$references) {
    root  <- file.path(test_dir, "..", directory)
    files <- sort(list.files(root, recursive = TRUE), method = "radix")
    files <- files[!grepl("[.]new[.][^.]+$", files)]
    key <- c(key, if (length(files) == 0L) {
      stats::setNames("missing", paste0("reference_", directory))
    } else {
      stats::setNames(vapply(file.path(root, files), .test_cache_file_md5, character(1)),
                      paste0("reference_", directory, "/", files))
    })
  }
  key
}

# The state of a case against its marker: "current" when the marker holds the
# key, "stale" with the names of the changed, added, and removed entries, or
# "missing" without a marker.
bayestools_certification_state <- function(case, key,
                                           marker_file = bayestools_certification_marker_file(case)) {
  marker <- .test_cache_marker_values(marker_file)
  if (length(marker) == 0L) {
    return(list(state = "missing", changed = character(), completed_at = NA_character_))
  }

  recorded <- marker[startsWith(names(marker), "key_")]
  names(recorded) <- substring(names(recorded), 5L)
  shared  <- intersect(names(key), names(recorded))
  changed <- c(
    shared[key[shared] != recorded[shared]],
    setdiff(names(key), names(recorded)),
    setdiff(names(recorded), names(key))
  )
  completed_at <- if ("completed_at" %in% names(marker)) unname(marker[["completed_at"]]) else NA_character_

  list(
    state        = if (length(changed) == 0L) "current" else "stale",
    changed      = sort(changed, method = "radix"),
    completed_at = completed_at
  )
}

bayestools_write_certification_marker <- function(case, key,
                                                  marker_file = bayestools_certification_marker_file(case)) {
  dir.create(dirname(marker_file), recursive = TRUE, showWarnings = FALSE)
  if (any(grepl("[\r\n]", key))) {
    stop("A certification key value spans lines.", call. = FALSE)
  }
  lines <- c(
    paste0("name: ", case),
    paste0("completed_at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0("key_", names(key), ": ", unname(key))
  )
  temporary <- paste0(marker_file, ".tmp")
  writeLines(lines, temporary, useBytes = TRUE)
  if (!file.rename(temporary, marker_file)) {
    unlink(temporary)
    stop("Cannot write the certification marker ", marker_file, ".", call. = FALSE)
  }
  invisible(marker_file)
}
