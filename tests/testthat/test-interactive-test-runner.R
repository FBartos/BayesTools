skip_if_not_test_profile("meta")


test_that("direct scenario loops keep changed snapshots and continue; managed runs flag them", {

  helper <- new.env(parent = globalenv())
  helper$.scenario_state <- new.env(parent = emptyenv())
  source(testthat::test_path("..", "scenarios", "helper-scenarios.R"), local = helper)
  expect_identical(helper$.scenario_resolve_timing_functions(c("bt_fit", "JAGS_fit")), "bt_fit")
  helper$.scenario_is_interactive <- function() TRUE
  helper$.scenario_snapshot_context <- function() NULL
  withr::local_envvar(c(BAYESTOOLS_SCENARIO_RUNNER = "FALSE", BAYESTOOLS_SCENARIO_UPDATE = "FALSE",
                        BAYESTOOLS_SCENARIO_REGENERATE = "FALSE"))
  root <- withr::local_tempdir()
  dir.create(file.path(root, "_snaps", "demo"), recursive = TRUE)
  dir.create(file.path(root, "results", "demo"), recursive = TRUE)
  names <- c("ridge", "lasso", "horseshoe")
  figures <- file.path(root, "_snaps", "demo", paste0(names, ".svg"))
  table <- file.path(root, "results", "demo", "estimates.txt")
  for (path in figures) writeLines("<svg/>", path)
  writeLines("old table", table)

  helper$scenario_start("demo", root = root, show_output = FALSE)
  expect_message(helper$scenario_text("estimates", 1), "saved for review")
  for (name in names) {
    expect_message(helper$scenario_plot(name, graphics::plot(1:3)), "saved for review")
  }
  expect_true(all(file.exists(helper$.scenario_candidate_path(c(figures, table)))))
  expect_true(all(vapply(figures, function(p) identical(readLines(p), "<svg/>"), logical(1))))
  expect_identical(readLines(table), "old table")
  expect_error(helper$scenario_plot("broken", stop("draw failed")), "draw failed")

  withr::local_envvar(c(BAYESTOOLS_SCENARIO_RUNNER = "TRUE"))
  helper$scenario_start("demo", root = root)
  expect_failure(helper$scenario_plot("ridge", graphics::plot(1:3)), "changed")
  expect_failure(helper$scenario_text("estimates", 1), "changed")
})


test_that("quiet LLM reporter counts skips without printing each reason", {

  output_path <- tempfile("bayestools-quiet-reporter-", fileext = ".txt")
  on.exit(unlink(output_path), add = TRUE)
  reporter <- bayestools_quiet_llm_reporter(file = output_path)
  skip <- structure(
    list(message = "routine profile skip"),
    class = c("expectation_skip", "expectation", "condition")
  )
  success <- structure(
    list(),
    class = c("expectation_success", "expectation", "condition")
  )
  failure <- tryCatch(
    testthat::expectation("failure", "deliberate failure"),
    error = identity
  )

  reporter$add_result("profiles", "quiet output", skip)
  reporter$add_result("profiles", "quiet output", success)
  reporter$add_result("profiles", "quiet output", failure)
  reporter$end_reporter()
  output <- readLines(output_path, warn = FALSE)

  expect_equal(reporter$n_skip, 1L)
  expect_equal(reporter$n_ok, 1L)
  expect_equal(reporter$n_fail, 1L)
  expect_true(any(grepl("deliberate failure", output, fixed = TRUE)))
  expect_true(any(grepl("SKIP 1", output, fixed = TRUE)))
  expect_false(any(grepl("routine profile skip", output, fixed = TRUE)))
})


test_that("interactive runner dispatches comprehensive and filtered profiles", {

  runner_path <- testthat::test_path("..", "..", ".dev", "test-tests.R")
  skip_if_not(
    file.exists(runner_path),
    "Repository interactive-runner source is unavailable in installed-package tests."
  )

  runner_env <- new.env(parent = globalenv())
  source(
    runner_path,
    local = runner_env
  )
  calls   <- list()
  cleaned <- 0L
  assign(
    ".run_bayestools_test_profile",
    function(profile, filter = NULL) {

      calls[[length(calls) + 1L]] <<- list(
        profile  = profile,
        filter   = filter,
        reporter = Sys.getenv("BAYESTOOLS_TEST_REPORTER"),
        agent     = Sys.getenv("AGENT", unset = NA_character_),
        quiet     = Sys.getenv("BAYESTOOLS_TEST_QUIET_SKIPS")
      )
      invisible(TRUE)
    },
    envir = runner_env
  )
  assign(
    ".bayestools_clean_test_cache",
    function(...) {
      cleaned <<- cleaned + 1L
      invisible(TRUE)
    },
    envir = runner_env
  )

  expected_formals <- c(
    "filter", "reporter", "refit", "update", "update_timings",
    "regenerate", "load_package", "stop_on_failure", "certification", "root"
  )
  expect_identical(names(formals(runner_env$test_tests)), expected_formals)
  expect_identical(formals(runner_env$test_tests)[["reporter"]], "progress")

  runner_env$test_tests(
    filter          = "JAGS-parameter-catalog",
    refit           = TRUE,
    load_package    = FALSE,
    stop_on_failure = TRUE,
    root            = testthat::test_path()
  )
  expect_identical(
    vapply(calls, `[[`, character(1), "profile"),
    c("fit", "filter")
  )
  expect_identical(calls[[2L]][["filter"]], "JAGS-parameter-catalog")
  expect_identical(calls[[2L]][["reporter"]], "progress")
  expect_true(is.na(calls[[2L]][["agent"]]))
  expect_identical(calls[[2L]][["quiet"]], "FALSE")
  expect_identical(cleaned, 1L)

  calls <- list()
  runner_env$test_tests(
    filter       = "interpret",
    load_package = FALSE,
    root         = testthat::test_path()
  )
  expect_identical(
    vapply(calls, `[[`, character(1), "profile"),
    "filter"
  )
  expect_identical(cleaned, 1L)

  calls <- list()
  runner_env$test_tests(
    filter       = "interpret",
    reporter     = "llm",
    load_package = FALSE,
    root         = testthat::test_path()
  )
  expect_identical(calls[[1L]][["reporter"]], "llm")
  expect_identical(calls[[1L]][["agent"]], "1")
  expect_identical(calls[[1L]][["quiet"]], "TRUE")

  calls <- list()
  runner_env$test_tests(
    load_package = FALSE,
    root         = testthat::test_path()
  )
  expect_identical(
    vapply(calls, `[[`, character(1), "profile"),
    c("all", "certification")
  )
  expect_identical(cleaned, 1L)

  calls <- list()
  runner_env$test_tests(
    certification = FALSE,
    load_package  = FALSE,
    root          = testthat::test_path()
  )
  expect_identical(
    vapply(calls, `[[`, character(1), "profile"),
    "all"
  )

  calls <- list()
  runner_env$test_tests(
    regenerate   = TRUE,
    load_package = FALSE,
    root         = testthat::test_path()
  )
  expect_identical(
    vapply(calls, `[[`, character(1), "profile"),
    c("all", "certification")
  )
  expect_identical(cleaned, 2L)

  expect_error(
    runner_env$test_tests(
      update_timings = TRUE,
      load_package   = FALSE,
      root           = testthat::test_path()
    ),
    "tests have no timing baselines"
  )
})

test_that("the resolver prefers the session binary and keeps PATH fallback", {

  runner_path <- testthat::test_path("..", "..", ".dev", "test-tests.R")
  skip_if_not(
    file.exists(runner_path),
    "Repository interactive-runner source is unavailable in installed-package tests."
  )
  expressions <- parse(runner_path, keep.source = FALSE)
  selected <- vapply(expressions, function(expression){
    is.call(expression) && length(expression) == 3L &&
      identical(expression[[1L]], as.name("<-")) &&
      identical(expression[[2L]], as.name(".bayestools_test_rscript"))
  }, logical(1))
  expect_equal(sum(selected), 1L)
  definition <- expressions[[which(selected)]][[3L]]
  fake <- tempfile("older-R-4.5.0-", fileext = ".exe")
  expect_true(file.create(fake))
  on.exit(unlink(fake), add = TRUE)
  child <- new.env(parent = baseenv())
  child$Sys.which <- function(names) stats::setNames(rep(fake, length(names)), names)
  resolver <- eval(definition, child)
  pinned <- file.path(R.home("bin"), if(.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  expect_true(file.exists(pinned))
  chosen <- resolver()
  expect_identical(normalizePath(chosen, winslash = "/"), normalizePath(pinned, winslash = "/"))
  child$R.home <- function(component = NULL) tempfile("missing-session-bin-")
  expect_identical(unname(resolver()), fake)
})
