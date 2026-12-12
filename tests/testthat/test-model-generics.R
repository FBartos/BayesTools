skip_if_not_test_profile("unit")

test_that("shared model generics dispatch on the first argument and pass method options", {

  fit <- structure(list(), class = "bt_generic_test")
  first <- c(summary_models = "object", log_lik = "object", marginal_means = "object",
             plot_diagnostic = "x", add_marglik = "object", add_loo = "object",
             add_waic = "object", dffits = "model", interpret = "object", plot_models = "x")
  for(name in names(first)){
    generic <- getExportedValue("BayesTools", name)
    expect_identical(names(formals(generic)), c(first[[name]], "..."))
    assign(paste0(name, ".bt_generic_test"), function(..., option) list(.Generic, ..1, option))
    expect_identical(generic(fit, option = 7), list(name, fit, 7))
  }
  # A method on a fitted model may itself take an inference or a model list.
  interpret.bt_generic_test <- function(object, inference) inference
  plot_models.bt_generic_test <- function(x, model_list) model_list
  expect_identical(interpret(fit, inference = 1), 1)
  expect_identical(plot_models(fit, model_list = 2), 2)
  tabular <- structure(data.frame(a = 1), class = c("bt_generic_test", "data.frame"))
  expect_identical(interpret(tabular, inference = 1), 1)
  expect_identical(plot_models(tabular, model_list = 2), 2)
})

test_that("dffits keeps the stats result for models without a method", {

  fit <- stats::lm(dist ~ speed, data = datasets::cars)
  expect_identical(BayesTools::dffits(fit), stats::dffits(fit))
})
