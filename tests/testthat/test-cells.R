test_that("bt_term_cells and bt_format_cell produce predictor-attached canonical labels across codings", {
  df <- expand.grid(
    alloc = factor(c("systematic", "alternate", "random"), levels = c("systematic", "alternate", "random")),
    f2    = factor(c("low", "high"), levels = c("low", "high")),
    rep   = 1:2
  )
  df$ablat <- seq(10, 50, length.out = nrow(df))

  # 1. Treatment factor x continuous slope: alloc[alternate]:ablat, alloc[random]:ablat
  d_tr <- bt_design(~ alloc * ablat, df, prefix = "mu", contrast = "treatment")
  c_tr <- bt_term_cells(d_tr, "alloc:ablat", keep_reference = FALSE)
  expect_identical(c_tr$labels, c("alloc[alternate]:ablat", "alloc[random]:ablat"))
  expect_identical(rownames(c_tr$block), c_tr$labels)
  # keep_reference = TRUE retains same canonical style for estimable cells + adds reference
  c_tr_full <- bt_term_cells(d_tr, "alloc:ablat", keep_reference = TRUE)
  expect_identical(c_tr_full$labels, c("alloc[systematic]:ablat", "alloc[alternate]:ablat", "alloc[random]:ablat"))
  expect_identical(c_tr_full$reference, c(TRUE, FALSE, FALSE))

  # 2. Both meandif AND orthonormal get [dif: ...] tags consistently
  for (ctr in c("meandif", "orthonormal")) {
    d_c <- bt_design(~ alloc * ablat, df, prefix = "mu", contrast = ctr)
    c_c <- bt_term_cells(d_c, "alloc:ablat")
    expect_identical(c_c$labels, c("alloc[dif: systematic]:ablat", "alloc[dif: alternate]:ablat", "alloc[dif: random]:ablat"))
    expect_true(all(c_c$cells$role[c_c$cells$predictor == "alloc"] == "dif"))
    expect_true(all(c_c$cells$role[c_c$cells$predictor == "ablat"] == "slope"))
  }

  # 3. Shared level names across two factors stay 100% unambiguous
  df_sh <- expand.grid(
    f1 = factor(c("ref", "low", "high"), levels = c("ref", "low", "high")),
    f2 = factor(c("ref", "low", "high"), levels = c("ref", "low", "high"))
  )
  d_sh <- bt_design(~ f1 * f2, df_sh, prefix = "mu", contrast = "treatment")
  c_sh <- bt_term_cells(d_sh, "f1:f2")
  expect_identical(c_sh$labels, c("f1[low]:f2[low]", "f1[high]:f2[low]", "f1[low]:f2[high]", "f1[high]:f2[high]"))
  expect_equal(anyDuplicated(c_sh$labels), 0L)

  # 4. Special characters in factor levels (commas, colons, brackets, literal "dif: a") quote cleanly and never collide!
  df_sp <- expand.grid(
    g = factor(c("a", "a,b", "dif: a", "x]y")),
    h = factor(c("b,c", "c"))
  )
  d_sp <- bt_design(~ g * h, df_sp, prefix = "mu", contrast = "independent")
  c_sp <- bt_term_cells(d_sp, "g:h")
  expect_equal(anyDuplicated(c_sp$labels), 0L)
  for (i in seq_along(c_sp$labels)) {
    expect_identical(bt_resolve_cell(c_sp$labels[i], c_sp$cells), i)
  }
})

test_that("bt_grid_cells and bt_resolve_cell handle canonical, reversed, numeric, and legacy selectors", {
  df <- expand.grid(
    alloc = factor(c("systematic", "alternate", "random"), levels = c("systematic", "alternate", "random")),
    rep   = 1:4
  )
  df$ablat <- seq(10, 50, length.out = nrow(df))
  d <- bt_design(~ alloc * ablat, df, prefix = "mu", contrast = "treatment")
  gc <- bt_grid_cells(d, "alloc:ablat")
  expect_true("alloc[alternate]:ablat[-1SD]" %in% gc$labels)
  expect_true("alloc[alternate], ablat[-1SD]" %in% gc$table_labels)

  target_row <- match("alloc[alternate]:ablat[-1SD]", gc$labels)
  target_val <- gc$cells$value[gc$cells$row == target_row & gc$cells$predictor == "ablat"]
  # Canonical, spaced, reversed axis order, +1SD/mean aliases, and legacy forms all resolve cleanly
  expect_identical(bt_resolve_cell("alloc[alternate]:ablat[-1SD]", gc$cells), target_row)
  expect_identical(bt_resolve_cell("alloc[alternate] : ablat[-1SD]", gc$cells), target_row)
  expect_identical(bt_resolve_cell("ablat[-1SD]:alloc[alternate]", gc$cells), target_row)
  expect_identical(bt_resolve_cell("alloc:ablat[alternate,-1SD]", gc$cells), target_row)
  expect_identical(bt_resolve_cell("alloc:ablat[alternate, -1SD]", gc$cells), target_row)
  expect_identical(bt_resolve_cell("alloc:ablat[ablat=-1SD, alloc=alternate]", gc$cells), target_row)
  expect_identical(bt_resolve_cell(sprintf("alloc[alternate]:ablat[%.2f]", target_val), gc$cells), target_row)
  expect_identical(bt_resolve_cell("alloc[alternate]:ablat[mean]", gc$cells),
                   match("alloc[alternate]:ablat[0SD]", gc$labels))
  expect_identical(bt_resolve_cell("alloc[alternate]:ablat[+1SD]", gc$cells),
                   match("alloc[alternate]:ablat[1SD]", gc$labels))

  # Reject dif: on treatment/marginal axes; reject legacy when aliases = FALSE
  c_tr <- bt_term_cells(d, "alloc:ablat")
  expect_identical(bt_resolve_cell("alloc:ablat[random]", c_tr$cells),
                   match("alloc[random]:ablat", c_tr$labels))
  expect_error(bt_resolve_cell("alloc[dif: random]:ablat", c_tr$cells), class = "BayesTools_cell_unknown")
  expect_error(bt_resolve_cell("alloc:ablat[random]", c_tr$cells, aliases = FALSE), class = "BayesTools_cell_unknown")

  # Ambiguous rounded numeric alias is refused
  amb_grid <- data.frame(
    alloc = factor(c("random", "random", "random"), levels = levels(df$alloc)),
    ablat = c(1.001, 1.002, 1.003)
  )
  gc_amb <- bt_grid_cells(d, "alloc:ablat", data = amb_grid)
  expect_error(bt_resolve_cell("alloc[random]:ablat[1.00]", gc_amb$cells), class = "BayesTools_cell_ambiguous")

  # Different values have different labels, also those that round to zero
  expect_identical(gc_amb$labels, paste0("alloc[random]:ablat[", c("1.001", "1.002", "1.003"), "]"))
  expect_identical(vapply(gc_amb$labels, bt_resolve_cell, 0L, cells = gc_amb$cells, USE.NAMES = FALSE), 1:3)
  small <- bt_design(~ x, data.frame(x = c(.0005, .001, .002, .0035)), prefix = "mu")
  expect_identical(bt_grid_cells(small, "x", data = data.frame(x = c(0, .0005, .002, .0035)))$labels, paste0("x[", c("0", "0.0005", "0.002", "0.0035"), "]"))
  expect_identical(bt_grid_cells(small, "x", data = data.frame(x = .0005))$labels, "x[0.0005]")

  # Locale independence under OutDec = ","
  old_dec <- options(OutDec = ",")
  on.exit(options(old_dec), add = TRUE)
  gc_loc <- bt_grid_cells(d, "alloc:ablat", data = data.frame(alloc = factor("random", levels = levels(df$alloc)), ablat = 19.01846))
  expect_identical(gc_loc$labels, "alloc[random]:ablat[19.02]")
})

test_that("factor levels with apostrophes, quotes, brackets, and backslashes round-trip through bt_tokens, bt_affine, and bt_resolve_cell", {
  lvls <- c("O'Brien", "5 [mg]", "A]B", 'a"b', "a\\b", "dif: x", "a,b")
  df <- data.frame(g = factor(lvls, levels = lvls), y = seq_along(lvls))
  d <- bt_design(~ g, df, prefix = "mu", contrast = "independent")
  tc <- bt_term_cells(d, "g")
  expect_equal(length(tc$labels), length(lvls))
  resolve <- function(lbl) {
    idx <- bt_resolve_cell(lbl, tc$cells)
    list(weights = setNames(1, paste0("r", idx)), offset = 0)
  }
  for (i in seq_along(tc$labels)) {
    lbl <- tc$labels[i]
    # 1. Exact bt_parse_cell + bt_resolve_cell
    expect_identical(bt_resolve_cell(lbl, tc$cells), i)
    # 2. bt_tokens statement split
    stmt <- paste(lbl, "> 0")
    toks <- bt_tokens(stmt, "<=|>=|<|>|==|=", outside = TRUE)
    expect_identical(toks$op, ">")
    expect_identical(toks$terms, c(lbl, "0"))
    # 3. bt_affine expression parse & resolve
    aff <- bt_affine(toks$terms[1L], resolve)
    expect_identical(names(aff$weights), paste0("r", i))
  }
  # Contrast between two special-character levels also parses cleanly
  diff_stmt <- paste(tc$labels[1L], "-", tc$labels[2L], "> 0")
  toks_d <- bt_tokens(diff_stmt, "<=|>=|<|>|==|=", outside = TRUE)
  aff_d <- bt_affine(toks_d$terms[1L], resolve)
  expect_equal(aff_d$weights, c(r1 = 1, r2 = -1))
  # Hand-typed unquoted apostrophe inside brackets also scans cleanly
  expect_identical(bt_tokens("g[O'Brien] > 0", "<=|>=|<|>|==|=", outside = TRUE)$terms,
                   c("g[O'Brien]", "0"))
  # Round 2 P2.8: '#' inside factor level selector round-trips while outside '#' is still rejected
  df_hash <- data.frame(g = factor(c("Arm #1", "Arm #2")), y = 1:2)
  d_hash <- bt_design(~ g, df_hash, prefix = "mu", contrast = "independent")
  tc_hash <- bt_term_cells(d_hash, "g")
  res_hash <- function(lbl) list(weights = setNames(1, paste0("r", bt_resolve_cell(lbl, tc_hash$cells))), offset = 0)
  tok_h <- bt_tokens(paste(tc_hash$labels[1L], "> 0"), "<=|>=|<|>|==|=", outside = TRUE)
  expect_identical(names(bt_affine(tok_h$terms[1L], res_hash)$weights), "r1")
  expect_error(bt_affine("g[Arm #1] # trailing comment", res_hash), class = "BayesTools_hypothesis_statement")
})

test_that("cells of transformed and wide terms name their columns and settings", {
  set.seed(1)
  data <- data.frame(x = seq(1, 8, length.out = 24), f = factor(rep(c("a", "b", "c"), 8)))
  design <- bt_design(~ log(x) + f:poly(x, 2) + cut(x, c(0, 4, 8)), data, contrast = "treatment")
  cells <- bt_term_cells(design, "log(x)")
  expect_identical(cells$labels, "log(x)")
  wide <- bt_term_cells(design, "f:poly(x, 2)")
  expect_identical(wide$labels, c("f[b]:poly(x, 2)1", "f[c]:poly(x, 2)1", "f[b]:poly(x, 2)2", "f[c]:poly(x, 2)2"))
  expect_equal(unname(wide$block), diag(4))
  for (row in 1:4) expect_identical(bt_resolve_cell(wide$labels[row], wide$cells), row)

  # a grid varies the variable that a call reads
  grid <- bt_grid_cells(design, "log(x)")
  expect_identical(grid$labels, c("x[-1SD]", "x[0SD]", "x[1SD]"))
  expect_equal(grid$cells$value, mean(data$x) + c(-1, 0, 1) * stats::sd(data$x), tolerance = 0.03)
  binned <- bt_grid_cells(design, "cut(x, c(0, 4, 8))")
  expect_identical(unique(binned$cells$predictor), "x")
  expect_identical(nrow(binned$data), 2L)
})

test_that("printed names are quoted where a statement contains them", {
  labels <- c("(Intercept)", "x", "log(x)", "factor(k)[dif: 4]", "factor(k)[dif: 6]", "cut(x, c(0, 1))[dif: \"(0,1]\"]", "visit", "visitpost-1",
              "sigma_factor(k)[dif: 4]", "f[dif: b]:log(x)", "poly(x, 2)1", "x > 1TRUE", "a`b")
  quoted <- function(text) bt_quote_labels(text, labels)
  expect_identical(quoted("factor(k)[dif: 4] - factor(k)[dif: 6] > 0"), "`factor(k)[dif: 4]` - `factor(k)[dif: 6]` > 0")
  expect_identical(quoted("sigma_factor(k)[dif: 4]=0"), "`sigma_factor(k)[dif: 4]`=0")
  expect_identical(quoted("cut(x, c(0, 1))[dif: \"(0,1]\"] > 0"), "`cut(x, c(0, 1))[dif: \"(0,1]\"]` > 0")
  expect_identical(quoted("f[dif: b]:log(x) - 2*(log(x) - x) < .1"), "`f[dif: b]:log(x)` - 2*(`log(x)` - x) < .1")
  expect_identical(quoted("x > 1TRUE > poly(x, 2)1"), "`x > 1TRUE` > `poly(x, 2)1`")
  expect_identical(quoted("a`b > 0"), "`a\\`b` > 0")
  expect_identical(quoted("visitpost-1 > 0"), "`visitpost-1` > 0")
  # a difference, a quoted name, a longer name and the argument of another call
  for (text in c("visit - 1 > 0", "x-1 > 0", "`log(x)` > 0", "z:log(x) > 0", "sigma_(Intercept) > 0", "sd(log(x) | g) > 0", "cor(1, log(x) | g) = 0")) {
    expect_identical(quoted(text), text)
  }
  resolve <- function(label) list(weights = setNames(1, label), offset = 0)
  terms <- bt_tokens(quoted("x > 1TRUE - visitpost-1 > a`b"), "<|>|=", outside = TRUE)$terms
  expect_identical(names(bt_affine(terms[1L], resolve)$weights), c("x > 1TRUE", "visitpost-1"))
  expect_identical(names(bt_affine(terms[2L], resolve)$weights), "a`b")
  expect_identical(bt_quote_labels("log(x) > 0", NULL), "log(x) > 0")
  # levels in single quotes
  expect_identical(quoted("f['log(x)'] > 0"), "f['log(x)'] > 0")
  expect_identical(quoted("f[dif: 'visitpost-1'] - visitpost-1 > 0"), "f[dif: 'visitpost-1'] - `visitpost-1` > 0")
  # operators and brackets within a printed name do not split the statement
  named <- c("I(z > 0)[TRUE]", "gpre vs post", "cut(x, c(0, 1))(0,1]")
  expect_identical(bt_tokens("I(z > 0)[TRUE] > 0", ">", labels = named)$terms, c("I(z > 0)[TRUE]", "0"))
  expect_identical(bt_tokens("gpre vs post > 0 vs gpre vs post < 0", "\\s+vs\\s+", TRUE, named)$terms, c("gpre vs post > 0", "gpre vs post < 0"))
  expect_identical(bt_tokens("cut(x, c(0, 1))(0,1] = 0", "=", TRUE, named)$terms, c("cut(x, c(0, 1))(0,1]", "0"))
  expect_error(bt_quote_labels("x > 0", NA_character_), class = "bt_error")
})
