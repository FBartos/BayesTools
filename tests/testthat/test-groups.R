test_that("new data keep fitted groups and separate new ones", {
  fitted <- data.frame(study = c("A", "A", "B"), estimate = c(1, 2, 1))
  keys <- bt_group_key(fitted, c("study", "estimate"))
  match <- function(data, ...) bt_match_groups(data, c("study", "estimate"), keys, ...)
  expect_identical(match(fitted[c(3, 1), ]), c(3L, 1L))
  # every row with a missing label has its own group, also without the column
  expect_identical(match(data.frame(study = c("A", NA, NA), estimate = c(NA, 1, 1))), 4:6)
  expect_identical(match(data.frame(study = c("A", "A"))), 4:5)
  # labels in new_groups are shared by rows
  new <- data.frame(study = c("C", "A", "C", "C", NA), estimate = c(1, 2, 1, 2, 1))
  expect_identical(match(new, new_groups = "C"), c(4L, 2L, 4L, 5L, 6L))
  expect_error(match(new), "no group study = \"C\", estimate = \"1\"", class = "BayesTools_unknown_group")
  expect_error(match(data.frame(study = "B", estimate = 2)), class = "BayesTools_unknown_group")
  expect_error(match(fitted, new_groups = "B"), "in 'new_groups' and in the fitted data", class = "BayesTools_invalid_group")
  expect_error(match(fitted, new_groups = NA), class = "BayesTools_invalid_group")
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
