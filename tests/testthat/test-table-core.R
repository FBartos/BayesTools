test_that("bt_table and bt_table_set store full-precision plain data, validate strictly, and serialize cleanly", {
  cols_inc <- list(
    bt_column_spec("prior_prob", "Prior prob.", type = "prob"),
    bt_column_spec("post_prob", "Post. prob.", type = "prob"),
    bt_column_spec("inclusion_BF", "Inclusion BF", type = "bf",
                   bf = list(kind = "inclusion", direction = "10", scale = "linear"),
                   export_name = "inclusion_BF"),
    bt_column_spec("BF_error", "error%(Inclusion BF)", type = "percent", export_name = "BF_error_percent")
  )
  inc_data <- data.frame(
    prior_prob = c(0.5, 0.5, 0.5),
    post_prob  = c(0.985, 0.931, 1.0),
    inclusion_BF = c(66.568, 13.409, 14999),
    BF_error   = c(8.864, 4.236, NA_real_)
  )
  inc_rows <- data.frame(
    id = c("eff", "study", "esid"),
    component = rep("inclusion", 3L),
    parameter = c("Effect", "Heterogeneity: study", "Heterogeneity: study:esid"),
    label = c("Effect", "Heterogeneity: study", "Heterogeneity: study:esid"),
    role = rep("inclusion", 3L),
    stringsAsFactors = FALSE
  )
  inc_cells <- data.frame(
    row_id = "esid", column = "inclusion_BF", bound_operator = ">",
    status = "bounded", reason = "unvisited_exclusion",
    log_bf10 = log(14999), prov_num = 14999, prov_den = 1,
    stringsAsFactors = FALSE
  )
  t_inc <- bt_table("inclusion", inc_data, cols_inc, inc_rows,
                    title = "Component Inclusion", cells = inc_cells)

  cols_est <- list(
    bt_column_spec("Mean", "Mean", type = "number"),
    bt_column_spec("SD", "SD", type = "number"),
    bt_column_spec("CI_0.025", "0.025", type = "number", overtitle = "95% CI",
                   interval = list(kind = "CI", probability = 0.025, endpoint = "lower")),
    bt_column_spec("CI_0.5", "0.5", type = "number",
                   interval = list(kind = "CI", probability = 0.5, endpoint = "point")),
    bt_column_spec("CI_0.975", "0.975", type = "number", overtitle = "95% CI",
                   interval = list(kind = "CI", probability = 0.975, endpoint = "upper")),
    bt_column_spec("MCMC_error", "error(MCMC)", type = "mcse"),
    bt_column_spec("ESS", "ESS", type = "ess"),
    bt_column_spec("R_hat", "R-hat", type = "rhat")
  )
  est_data <- data.frame(
    Mean = c(0.3612345, 0.2624567),
    SD = c(0.095, 0.100),
    CI_0.025 = c(0.177, 0.074),
    CI_0.5 = c(0.359, 0.256),
    CI_0.975 = c(0.557, 0.479),
    MCMC_error = c(0.001001, 0.001124),
    ESS = c(8994.3, 8043.6),
    R_hat = c(1.0001, 1.0002)
  )
  est_rows <- data.frame(
    id = c("mu", "tau_study"),
    component = rep("common", 2L),
    parameter = c("mu", "tau(study)"),
    role = c("coefficient", "sd"),
    stringsAsFactors = FALSE
  )
  t_est <- bt_table("common", est_data, cols_est, est_rows, title = "Common Estimates")

  rep_obj <- bt_table_set(list(t_inc, t_est), id = "summary",
                          title = "Bayesian Model-Averaged Multivariate Model",
                          subtitle = "k = 100")

  # 1. Plain data, full precision preserved, serialization round-trip identical
  expect_false(is.data.frame(t_inc))
  expect_identical(t_est$data$Mean[1L], 0.3612345)
  expect_identical(t_est["mu", "Mean"], 0.3612345)
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(rep_obj, tf)
  expect_identical(readRDS(tf), rep_obj)

  # 2. Console rendering uses adaptive Mode B @ 0.1 BFs, 5dp mcse, integer ESS, and does not mutate data
  out_txt <- paste(capture.output(print(rep_obj)), collapse = "\n")
  expect_true(grepl("66\\.57", out_txt))
  expect_true(grepl("13\\.41", out_txt))
  expect_true(grepl(">14999\\b", out_txt))
  expect_true(grepl("0\\.00100", out_txt))
  expect_true(grepl("8994", out_txt))
  expect_identical(t_inc$data$inclusion_BF[1L], 66.568)

  # 3. as.data.frame() and data.frame() match identically with companion bound column
  df1 <- as.data.frame(rep_obj)
  df2 <- data.frame(rep_obj)
  expect_identical(df1, df2)
  expect_identical(names(df1)[1:2], c("component", "parameter"))
  expect_true("inclusion_BF_bound_operator" %in% names(df1))
  expect_identical(df1$inclusion_BF_bound_operator[1:3], c(NA_character_, NA_character_, ">"))
  expect_true(is.numeric(df1$Mean) && is.numeric(df1$inclusion_BF))
  expect_equal(df1$Mean[4L], 0.3612345)

  # 4. Row subsetting reorders/duplicates rows while preserving cell bounds and anchored footnotes
  t_note <- bt_table("inc2", inc_data, cols_inc, inc_rows, cells = inc_cells,
                     footnotes = list(list(text = "Bounded note", row_ids = "esid", columns = "inclusion_BF")))
  t_sub <- bt_table_subset(t_note, c(3L, 1L, 3L))
  expect_equal(nrow(t_sub), 3L)
  expect_equal(nrow(bt_table_cells(t_sub)), 2L)
  expect_identical(bt_table_cells(t_sub)$row_id, bt_table_rows(t_sub)$id[c(1L, 3L)])
  expect_identical(t_sub$footnotes[[1L]]$row_ids, bt_table_rows(t_sub)$id[c(1L, 3L)])

  # 5. Strict validation rejects formatted strings in numeric columns, attributes, dangling anchors, closures
  bad_df <- inc_data
  bad_df$inclusion_BF <- c("66.57", "13.41", ">14999")
  expect_error(bt_table("bad", bad_df, cols_inc, inc_rows), class = "BayesTools_table_type_error")
  attr_df <- inc_data
  attr(attr_df$inclusion_BF, "bound_operator") <- c(NA, NA, ">")
  expect_error(bt_table("bad2", attr_df, cols_inc, inc_rows), class = "BayesTools_table_schema_error")
  expect_error(bt_table("bad3", inc_data, cols_inc, inc_rows,
                        cells = data.frame(row_id = "missing", column = "inclusion_BF", stringsAsFactors = FALSE)),
               class = "BayesTools_table_reference_error")
  expect_error(bt_table("bad4", inc_data, cols_inc, inc_rows, metadata = list(fn = function(z) z)),
               class = "BayesTools_table_schema_error")
})

test_that("bt_law_info restores Moment(mode), InvMoment(mode, df), and Exponential(rate) labels", {
  expect_identical(bt_law_info(prior("moment", list(-0.5)))$label, "Moment(0.5)")
  expect_identical(bt_law_info(prior("moment", list(mode = 0.5, order = 2)))$label,
                   "Moment(mode = 0.5, order = 2)")
  expect_identical(bt_law_info(prior("moment", list(mode = 0.5, location = 0.2)))$label,
                   "Moment(mode = 0.5, location = 0.2)")
  expect_identical(bt_law_info(prior("invmoment", list(-0.5, 3)))$label, "InvMoment(0.5, 3)")
  expect_identical(bt_law_info(prior("invmoment", list(mode = 0.5, df = 3, order = 2)))$label,
                   "InvMoment(mode = 0.5, df = 3, order = 2)")
  expect_identical(bt_law_info(prior("exponential", list(1.5)))$label, "Exponential(1.5)")
  expect_identical(bt_law_info(prior("exponential", list(1.5)))$short_label, "Exp(1.5)")
})

test_that("bt_table supports logical columns, visible = FALSE, 1D [, 2D subsetting, and duplicate export names", {
  df <- data.frame(
    param = c("a", "b"),
    flag  = c(TRUE, FALSE),
    p1    = c(0.1, 0.2),
    p2    = c(0.1, 0.2),
    stringsAsFactors = FALSE
  )
  cols <- list(
    bt_column_spec("param", "Parameter", type = "string", visible = FALSE),
    bt_column_spec("flag", "Active", type = "logical"),
    bt_column_spec("p1", "0.1", type = "number", export_name = "CI_0.1"),
    bt_column_spec("p2", "0.1", type = "number", export_name = "CI_0.1")
  )
  rows <- data.frame(id = c("r1", "r2"), component = "est", parameter = c("a", "b"),
                     label = c("a", "b"), role = "estimate", stringsAsFactors = FALSE)
  tbl <- bt_table("t1", df, cols, rows,
                  warnings = list(
                    list(text = "flag warn", row_ids = "r2", columns = "flag"),
                    list(text = "p1 warn", row_ids = "r1", columns = "p1")
                  ))
  expect_identical(tbl$flag, c(TRUE, FALSE))
  expect_identical(tbl$parameter, c("a", "b"))
  expect_identical(names(tbl[c("flag", "p1")]), c("flag", "p1"))
  # Print hides visible = FALSE column
  printed <- capture.output(print(tbl))
  expect_false(any(grepl("Parameter", printed, fixed = TRUE)))
  expect_true(any(grepl("Active", printed, fixed = TRUE)))
  # as.data.frame preserves duplicate export_name columns
  out_df <- as.data.frame(tbl)
  expect_identical(ncol(out_df), 6L)
  expect_equal(out_df[[5L]], out_df[[6L]])
  # 2D bt_table_subset filters rows, columns, and column-anchored warnings
  sub_p1 <- bt_table_subset(tbl, i = 1L, j = c("param", "p1"))
  expect_identical(names(sub_p1$columns), c("param", "p1"))
  expect_length(sub_p1$warnings, 1L)
  expect_identical(sub_p1$warnings[[1L]]$text, "p1 warn")
  sub_flag_r1 <- bt_table_subset(tbl, i = 1L, j = "flag")
  expect_length(sub_flag_r1$warnings, 0L)

  # rbind.bt_table combines compatible tables, reindexes row IDs/cells/warnings, and preserves shared subclass
  t_a <- tbl
  t_b <- tbl
  class(t_a) <- c("custom_tbl", "bt_table")
  class(t_b) <- c("custom_tbl", "bt_table")
  comb <- rbind(t_a, t_b)
  expect_s3_class(comb, "custom_tbl")
  expect_s3_class(comb, "bt_table")
  expect_identical(nrow(comb), 4L)
  expect_identical(length(unique(comb$rows$id)), 4L)
  expect_length(comb$warnings, 4L)
  expect_identical(comb$warnings[[3L]]$row_ids, comb$rows$id[4L])
  expect_error(rbind(tbl, sub_flag_r1), class = "BayesTools_table_schema_error")
})

test_that("bt_table cross-review fixes: $component, [1,], rbind schema/empty/set, duplicate export_name in sets, non-BF bounds, hidden cols, metadata remap, plain rows", {
  # 1. F5: $component and [[ return data column (or per-row rows$component) before schema scalar
  d_multi <- data.frame(component = c("conditional/x", "conditional/g", "conditional/g"),
                        Mean = c(0.1, 0.2, 0.3), stringsAsFactors = FALSE)
  c_multi <- list(bt_column_spec("component", "Component", type = "string"),
                  bt_column_spec("Mean", "Mean", type = "number"))
  r_multi <- data.frame(id = c("r1", "r2", "r3"), component = d_multi$component,
                        parameter = c("x", "g[a]", "g[b]"), stringsAsFactors = FALSE)
  t_multi <- bt_table("cond", d_multi, c_multi, r_multi, component = "conditional/x")
  expect_identical(t_multi$component, c("conditional/x", "conditional/g", "conditional/g"))
  expect_identical(t_multi[["component"]], c("conditional/x", "conditional/g", "conditional/g"))
  expect_identical(nrow(t_multi[t_multi$component == "conditional/g", ]), 2L)

  # F5 variant: multi-component rows$component even when component is not a data column
  t_mm <- bt_table("mm", data.frame(Mean = c(0.1, 0.2)),
                   list(bt_column_spec("Mean", "Mean", type = "number")),
                   data.frame(id = c("r1", "r2"), component = c("g", "h"), parameter = c("g[a]", "h[a]"),
                              stringsAsFactors = FALSE),
                   component = "marginal_means")
  expect_identical(t_mm$component, c("g", "h"))
  expect_identical(nrow(t_mm[t_mm$component == "g", ]), 1L)

  # F11: single-row subsetting returns a 1-row data.frame (not a list)
  row1 <- t_multi[1, ]
  expect_true(is.data.frame(row1))
  expect_identical(nrow(row1), 1L)
  expect_identical(ncol(row1), 2L)

  # P1.8: rbind refuses BF10 vs BF01 or different export_name/interval/scale
  bf10 <- bt_table("b1", data.frame(BF = 4),
                   list(bt_column_spec("BF", "BF", type = "bf",
                                       bf = list(kind = "bf", direction = "10", scale = "linear"),
                                       export_name = "BF10")),
                   data.frame(id = "r1", component = "b", parameter = "A", stringsAsFactors = FALSE))
  bf01 <- bt_table("b2", data.frame(BF = 0.25),
                   list(bt_column_spec("BF", "BF", type = "bf",
                                       bf = list(kind = "bf", direction = "01", scale = "linear"),
                                       export_name = "BF01")),
                   data.frame(id = "r1", component = "b", parameter = "B", stringsAsFactors = FALSE))
  expect_error(rbind(bf10, bf01), class = "BayesTools_table_schema_error")

  # P2.10: rbind with empty tables (empty-first, empty-last, all-empty)
  bf_empty <- bt_table_subset(bf10, integer(0))
  expect_identical(nrow(rbind(bf_empty, bf10)), 1L)
  expect_identical(nrow(rbind(bf10, bf_empty)), 1L)
  expect_identical(nrow(rbind(bf_empty, bf_empty)), 0L)

  # F10: rbind.bt_table_set raises a classed error
  ts1 <- bt_table_set(list(bf10), id = "s1")
  expect_error(rbind(ts1, ts1), class = "BayesTools_table_schema_error")

  # P1.9: as.data.frame.bt_table_set preserves duplicate export_name columns across tables
  t_dup1 <- bt_table("d1", data.frame(a = 0.1, b = 0.9),
                     list(bt_column_spec("a", "0.5", type = "number", export_name = "CI_0.5"),
                          bt_column_spec("b", "0.5", type = "number", export_name = "CI_0.5")),
                     data.frame(id = "r1", component = "c1", parameter = "mu", stringsAsFactors = FALSE))
  t_dup2 <- bt_table("d2", data.frame(a = 0.2, b = 0.8),
                     list(bt_column_spec("a", "0.5", type = "number", export_name = "CI_0.5"),
                          bt_column_spec("b", "0.5", type = "number", export_name = "CI_0.5")),
                     data.frame(id = "r1", component = "c2", parameter = "tau", stringsAsFactors = FALSE))
  df_dup <- as.data.frame(bt_table_set(list(t_dup1, t_dup2)))
  expect_identical(names(df_dup), c("component", "parameter", "CI_0.5", "CI_0.5"))
  expect_equal(df_dup[[3L]], c(0.1, 0.2))
  expect_equal(df_dup[[4L]], c(0.9, 0.8))

  # P2.9: bt_table_subset remaps raw_BF/raw_log_BF/density_rows and preserves subclass
  t_hyp <- bt_table("h", data.frame(BF = c(2.5, 0.4)),
                    list(bt_column_spec("BF", "BF", type = "bf")),
                    data.frame(id = c("h1", "h2"), component = "hyp", parameter = c("a", "b"),
                               stringsAsFactors = FALSE),
                    metadata = list(
                      raw_BF = c(2.5, 0.4),
                      raw_log_BF = log(c(2.5, 0.4)),
                      density_rows = list(data.frame(pt = 0), data.frame(pt = 0.1)),
                      density_diagnostics = data.frame(pt = c(0, 0.1))
                    ))
  class(t_hyp) <- c("mock_hyp", "bt_table")
  t_h2 <- bt_table_subset(t_hyp, 2L)
  expect_s3_class(t_h2, "mock_hyp")
  expect_equal(t_h2$metadata$raw_BF, 0.4)
  expect_equal(t_h2$metadata$raw_log_BF, log(0.4))
  expect_equal(t_h2$metadata$density_diagnostics$pt, 0.1)

  # P2.11: non-BF bounds format with outward rounding
  t_bnd <- bt_table("bnd", data.frame(p = c(0.0031, 0.9999)),
                    list(bt_column_spec("p", "P", type = "prob")),
                    data.frame(id = c("r1", "r2"), component = "c", parameter = c("lo", "hi"),
                               stringsAsFactors = FALSE),
                    cells = data.frame(row_id = c("r1", "r2"), column = c("p", "p"),
                                       bound_operator = c("<", ">"), status = c("bounded", "bounded"),
                                       stringsAsFactors = FALSE))
  fmt_bnd <- bt_format_table(t_bnd)
  expect_identical(fmt_bnd$P, c("<0.004", ">0.999"))

  # P2.12: data.frame columns spec preserves visible & bf_scale; all-hidden non-parameter stays hidden
  cols_df <- data.frame(
    name = c("secret", "logbf"),
    title = c("Secret", "log(BF)"),
    type = c("number", "bf"),
    visible = c(FALSE, TRUE),
    bf_scale = c(NA_character_, "log"),
    stringsAsFactors = FALSE
  )
  t_cdf <- bt_table("cdf", data.frame(secret = 42, logbf = -2.5), cols_df,
                    data.frame(id = "r1", component = "c", parameter = "x", stringsAsFactors = FALSE))
  expect_false(isTRUE(t_cdf$columns$secret$visible))
  expect_identical(t_cdf$columns$logbf$bf$scale, "log")
  txt_cdf <- paste(capture.output(print(t_cdf)), collapse = "\n")
  expect_false(grepl("Secret", txt_cdf, fixed = TRUE))
  expect_true(grepl("-2.500", txt_cdf, fixed = TRUE))
  t_only_secret <- bt_table_subset(t_cdf, j = "secret")
  expect_identical(ncol(bt_format_table(t_only_secret)), 0L)
  expect_false(grepl("42", paste(capture.output(print(t_only_secret)), collapse = "\n"), fixed = TRUE))

  # P2.14: non-plain objects in rows fail validation
  bad_rows <- data.frame(id = "r1", component = "c", parameter = "x", stringsAsFactors = FALSE)
  bad_rows$env <- I(list(new.env(parent = emptyenv())))
  expect_error(bt_table("env_row", data.frame(a = 1), list(bt_column_spec("a")), bad_rows),
               class = "BayesTools_table_schema_error")

  # Round 2 P1.4: duplicate export names preserve parent-bound pairing regardless of table order
  cols_ci2 <- list(
    bt_column_spec("low", "low", type = "number", export_name = "CI"),
    bt_column_spec("high", "high", type = "number", export_name = "CI")
  )
  t_b1 <- bt_table("A", data.frame(low = 0.01, high = 0.99), cols_ci2,
                   data.frame(id = "r1", component = "A", parameter = "mu", stringsAsFactors = FALSE),
                   cells = data.frame(row_id = "r1", column = "low", bound_operator = "<", status = "bounded", stringsAsFactors = FALSE))
  t_b2 <- bt_table("B", data.frame(low = 0.01, high = 0.99), cols_ci2,
                   data.frame(id = "r1", component = "B", parameter = "mu", stringsAsFactors = FALSE),
                   cells = data.frame(row_id = "r1", column = "high", bound_operator = ">", status = "bounded", stringsAsFactors = FALSE))
  df_ab <- as.data.frame(bt_table_set(list(t_b1, t_b2)))
  expect_identical(names(df_ab), c("component", "parameter", "CI", "CI_bound_operator", "CI", "CI_bound_operator"))
  expect_identical(df_ab[[4L]], c("<", NA_character_))
  expect_identical(df_ab[[6L]], c(NA_character_, ">"))
  df_ba <- as.data.frame(bt_table_set(list(t_b2, t_b1)))
  expect_identical(names(df_ba), c("component", "parameter", "CI", "CI_bound_operator", "CI", "CI_bound_operator"))
  expect_identical(df_ba[[4L]], c(NA_character_, "<"))
  expect_identical(df_ba[[6L]], c(">", NA_character_))
})
