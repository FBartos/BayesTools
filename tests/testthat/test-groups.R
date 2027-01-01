test_that("new data keep fitted groups and separate new ones", {
  fitted <- data.frame(study = c("A", "A", "B"), estimate = c(1, 2, 1))
  keys <- bt_group_key(fitted, c("study", "estimate"))
  match <- function(data, ...) bt_match_groups(data, c("study", "estimate"), keys, ...)
  expect_identical(match(fitted[c(3, 1), ]), c(3L, 1L))
  # every row with a missing label has its own group, also without the column
  expect_identical(match(data.frame(study = c("A", NA, NA), estimate = c(NA, 1, 1))), 4:6)
  expect_identical(match(data.frame(study = c("A", "A"))), 4:5)
  # other labels are shared by rows, with a warning
  new <- data.frame(study = c("C", "A", "C", "C", NA), estimate = c(1, 2, 1, 2, 1))
  expect_warning(index <- match(new), "no groups study = \"C\", estimate = \"1\"; study = \"C\", estimate = \"2\"\\. Their", class = "BayesTools_new_groups")
  expect_identical(index, c(4L, 2L, 4L, 5L, 6L))
  expect_warning(match(data.frame(study = "B", estimate = 2)), "no group study = \"B\", estimate = \"2\"\\. Its", class = "BayesTools_new_groups")
  expect_warning(match(data.frame(study = "B", estimate = 2:9)), "estimate = \"6\"; and 3 more", class = "BayesTools_new_groups")
  expect_no_warning(match(fitted))
})

test_that("one warning names the new groups of several grouping variables", {
  fitted <- data.frame(study = c("A", "A", "B"), estimate = c(1, 2, 1), lab = "x")
  new <- data.frame(study = c("C", "C", "A", NA), estimate = c(1, 2, 3, 1), lab = c("x", "y", "y", NA))
  match <- function() lapply(list("study", c("study", "estimate"), "lab", "lab"), function(columns) bt_match_groups(new, columns, unique(bt_group_key(fitted, columns))))
  warnings <- testthat::capture_warnings(index <- bt_collect_new_groups(match()))
  expect_identical(warnings, "The fitted data have no groups study = \"C\"; study = \"A\", estimate = \"3\"; lab = \"y\". Their effects are new draws.")
  expect_identical(index, suppressWarnings(match()))
  expect_no_warning(bt_collect_new_groups(match(), quiet = TRUE))
  expect_no_warning(bt_collect_new_groups(1))
  expect_warning(bt_collect_new_groups(warning("other")), "other")
  # times as they are written
  new <- data.frame(clock = as.POSIXct("2024-01-14 10:30:00", tz = "UTC"), wait = as.difftime(16, units = "hours"))
  expect_warning(bt_match_groups(new, c("clock", "wait"), character()), "clock = \"2024-01-14 10:30:00 UTC\", wait = \"16 hours\"",
                 class = "BayesTools_new_groups")
  # a label does not depend on the other times
  new <- data.frame(wait = as.difftime(c(5, 16, 5), units = "hours"), clock = as.POSIXct("2024-01-14", tz = "UTC") + c(0, 37800, 0), e = 1:3)
  for (time in c("wait", "clock")) {
    nested <- testthat::capture_warnings(bt_collect_new_groups({
      bt_match_groups(new, c(time, "e"), character())
      bt_match_groups(new[1L, ], time, character())
    }))
    label <- list(wait = c("16 hours", "5 hours"), clock = c("2024-01-14 10:30:00 UTC", "2024-01-14 UTC"))[[time]]
    expect_identical(nested, sprintf("The fitted data have no groups %1$s = \"%2$s\", e = \"2\"; %1$s = \"%3$s\". Their effects are new draws.",
                                     time, label[1L], label[2L]))
  }
})

test_that("group labels are compared as text without collisions", {
  one <- function(x, fitted) bt_match_groups(data.frame(g = x), "g", bt_group_key(data.frame(g = fitted), "g"))
  expect_identical(one(100000L, 1e5), 1L)
  expect_identical(one("100000", 1e5), 1L)
  expect_identical(one(factor("b", c("a", "b")), c("a", "b")), 2L)
  expect_identical(one(as.difftime(2, units = "hours"), as.difftime(120, units = "mins")), 1L)
  pairs <- data.frame(a = c("a", "a:b"), b = c("b:c", "c"))
  expect_length(unique(bt_group_key(pairs, c("a", "b"))), 2L)
  expect_error(bt_group_key(pairs, "d"), class = "BayesTools_invalid_group")
})

test_that("group labels do not depend on the display options and tables can be empty", {
  labels <- c(1e-5, 1.5, 1e5, 1e15, NA)
  text <- c("1e-05", "1.5", "100000", "1000000000000000", NA)
  expect_identical(bt_group_text(labels), text)
  for (option in list(list(scipen = 999, digits = 3), list(OutDec = ","))) {
    old <- options(option)
    changed <- suppressWarnings(bt_group_text(labels))
    options(old)
    expect_identical(changed, text)
  }
  expect_identical(bt_group_text(factor(c("b", NA))), c("b", NA))
  # long IDs, which read.csv() returns as doubles
  id <- 1234567890123450 + 1:3
  expect_identical(bt_group_text(id), c("1234567890123451", "1234567890123452", "1234567890123453"))
  expect_identical(bt_match_groups(data.frame(id = rev(id)), "id", bt_group_key(data.frame(id), "id")), 3:1)
  # dates are the text of their factor
  expect_identical(bt_group_text(as.Date(c("2024-01-14", NA))), c("2024-01-14", NA))
  # setdiff() of numeric labels can be empty
  expect_identical(bt_group_text(numeric()), character())
  expect_identical(bt_match_groups(data.frame(id = 2:1), "id", bt_group_key(data.frame(id = c(1, 2)), "id")), 2:1)
  empty <- data.frame(study = character())
  expect_identical(bt_group_key(empty, "study"), character())
  expect_identical(bt_match_groups(empty, "study", "1:A"), integer())
  expect_identical(bt_match_groups(empty, c("study", "arm"), "1:A|1:B"), integer())
})
