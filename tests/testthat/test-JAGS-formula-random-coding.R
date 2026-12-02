skip_if_not_test_profile("unit")

# Declared and R coding of random-coefficient blocks (attr(formula, "coding")).
# Block designs are checked against row-wise products of hand-built contrast
# columns, complete blocks against stats::model.matrix() and the construction
# of BayesTools 0.5.0 (the block formula with its intercept added back, the
# intercept column dropped for a block without one), and prediction, marginal
# covariance, and unscaling against direct computations from the draws.

.rc_data <- function(){

  data <- expand.grid(
    g  = factor(c("a", "b", "c"), levels = c("a", "b", "c")),
    h  = factor(c("u", "v", "w"), levels = c("u", "v", "w")),
    id = factor(c("s1", "s2", "s3", "s4")),
    KEEP.OUT.ATTRS = FALSE
  )
  data$x <- seq(-1.2, 1.4, length.out = nrow(data))
  data$z <- cos(seq_len(nrow(data)))
  data
}

.rc_contrasts <- c("treatment", "meandif", "orthonormal", "independent")

.rc_contrast_matrix <- function(levels, contrast){

  switch(contrast,
    treatment   = stats::contr.treatment(levels),
    meandif     = contr.meandif(levels),
    orthonormal = contr.orthonormal(levels),
    independent = contr.independent(levels)
  )
}

# The columns of a term: row-wise products of the columns of its components,
# the first component varying fastest ('codings' maps factors to contrasts).
.rc_term_columns <- function(data, components, codings){

  columns <- matrix(1, nrow(data), 1L)
  for(component in components){
    block <- if(component %in% names(codings)){
      .rc_contrast_matrix(levels(data[[component]]), codings[[component]])[
        as.integer(data[[component]]), , drop = FALSE]
    }else{
      matrix(as.numeric(data[[component]]), ncol = 1L)
    }
    columns <- do.call(cbind, lapply(seq_len(ncol(block)), function(j) columns * block[, j]))
  }
  unname(columns)
}

.rc_sd_prior <- function(){

  prior("normal", list(0, 1), truncation = list(0, Inf))
}

.rc_random <- function(contrasts = NULL, ...){

  prior_random(id = random_block(sd = .rc_sd_prior(), contrasts = contrasts, ...))
}

.rc_compile <- function(formula, contrasts = NULL, data = .rc_data(),
                        prior_list = list(intercept = prior("normal", list(0, 1))),
                        prior_random = .rc_random(contrasts), ...){

  suppressMessages(
    JAGS_formula(formula, "mu", data, prior_list, prior_random = prior_random, ...),
    classes = "BayesTools_formula_reference_zero"
  )
}

.rc_block <- function(compiled, block = "id"){

  blocks <- compiled$formula_design$random_effects
  blocks[[match(block, vapply(blocks, `[[`, character(1), "block_name"))]]
}

# The values of a design matrix, without names or attributes.
.rc_values <- function(x){

  matrix(as.numeric(x), nrow(x))
}

# The design columns of one term of a compiled block.
.rc_term <- function(block, label){

  term_i <- match(label, attr(stats::terms(block$term_formula), "term.labels"))
  block$model_matrix[, block$assign == term_i, drop = FALSE]
}

.rc_block_formula <- function(structure, block){

  stats::as.formula(paste0("~ 1 + ", structure, "(", block, " | id)"))
}

# The contrasts.arg of the factors of a block.
.rc_contrasts_arg <- function(data, codings){

  stats::setNames(lapply(names(codings), function(factor_name){
    .rc_contrast_matrix(levels(data[[factor_name]]), codings[[factor_name]])
  }), names(codings))
}

# The block design of BayesTools 0.5.0: stats::model.matrix() of the block
# formula with its intercept added back (R's codes of that formula), and the
# intercept column dropped for a block without one.
.rc_050_design <- function(block_formula, data, codings){

  with_intercept <- formula_add_intercept(block_formula)
  design <- stats::model.matrix(with_intercept, data,
    contrasts.arg = if(length(codings) > 0L) .rc_contrasts_arg(data, codings))
  if(attr(stats::terms(block_formula), "intercept") == 0L){
    assign <- attr(design, "assign")
    design <- design[, -1L, drop = FALSE]
    attr(design, "assign") <- assign[-1L]
  }
  design
}

.rc_messages <- function(expr){

  messages <- list()
  withCallingHandlers(expr, message = function(condition){
    messages[[length(messages) + 1L]] <<- condition
    invokeRestart("muffleMessage")
  })
  messages
}

test_that("declared coding builds each block term from its own factor codings", {

  data <- .rc_data()
  rows <- list(
    list(block = "1 + g + g:x", terms = list(g = "g", "g:x" = c("g", "x"))),
    list(block = "0 + g", terms = list(g = "g")),
    list(block = "0 + g:x", terms = list("g:x" = c("g", "x"))),
    list(block = "1 + g:h", terms = list("g:h" = c("g", "h")))
  )
  problems <- expectation_problems({
    for(contrast in .rc_contrasts){
      K <- if(contrast == "independent") 3L else 2L
      for(row in rows){
        factors <- intersect(c("g", "h"), unlist(row$terms))
        codings <- stats::setNames(rep(contrast, length(factors)), factors)
        # us() with two exchangeable units of a mean-difference or orthonormal
        # factor is refused (tested below); diag() has the same design
        structures <- if(row$block == "1 + g + g:x" && contrast %in% c("meandif", "orthonormal")){
          "diag"
        }else{
          c("diag", "us")
        }
        for(structure in structures){
          formula <- .rc_block_formula(structure, row$block)
          info <- paste(contrast, deparse(formula))
          block <- .rc_block(.rc_compile(formula, contrasts = codings, data = data))
          for(label in names(row$terms)){
            components <- row$terms[[label]]
            columns <- .rc_term(block, label)
            expect_identical(ncol(columns), as.integer(K^sum(components %in% factors)), info = paste(info, label))
            expect_equal(unname(columns), .rc_term_columns(data, components, codings[components[components %in% factors]]),
              tolerance = 1e-14, info = paste(info, label))
            # the names are those of the term in its saturated formula; an
            # independent factor keeps the names of BayesTools 0.5.0
            naming_formula <- if(contrast == "independent"){
              formula_add_intercept(block$term_formula)
            }else{
              stats::reformulate(paste(components, collapse = "*"))
            }
            named <- stats::model.matrix(naming_formula, data,
              contrasts.arg = .rc_contrasts_arg(data, codings[components[components %in% factors]]))
            expect_identical(
              block$raw_column_names[block$assign == match(label, attr(stats::terms(block$term_formula), "term.labels"))],
              colnames(named)[attr(named, "assign") == match(label, attr(stats::terms(naming_formula), "term.labels"))],
              info = paste(info, label)
            )
          }
          # without a block intercept, the block has no intercept column
          expect_identical(any(block$assign == 0L), startsWith(row$block, "1"), info = info)
        }
      }
    }
  })
  expect_identical(problems, character())

  # a block contrast override that differs from the fixed-factor contrast
  # codes every term of the block; without it the block inherits the fixed one
  normal <- prior("normal", list(0, 1))
  fixed <- list(intercept = normal, g = prior_factor("mnormal", list(0, 1), contrast = "meandif"))
  inherited <- .rc_block(.rc_compile(~ 1 + g + diag(1 + g + g:x | id), data = data, prior_list = fixed))
  override <- .rc_block(.rc_compile(~ 1 + g + diag(1 + g + g:x | id), data = data, prior_list = fixed,
    contrasts = c(g = "treatment")))
  expect_equal(unname(.rc_term(inherited, "g:x")), .rc_term_columns(data, c("g", "x"), c(g = "meandif")),
    tolerance = 1e-14)
  expect_equal(unname(.rc_term(override, "g")), .rc_term_columns(data, "g", c(g = "treatment")),
    tolerance = 0)
  expect_equal(unname(.rc_term(override, "g:x")), .rc_term_columns(data, c("g", "x"), c(g = "treatment")),
    tolerance = 0)
  expect_identical(override$raw_column_names, c("(Intercept)", "gb", "gc", "gb:x", "gc:x"))
})

test_that("blocks with every lower-order term keep the design of stats::model.matrix() and 0.5.0", {

  data <- .rc_data()
  blocks <- c("1 + g", "1 + g + x + g:x", "1 + g * h", "1 + x + z + x:z", "1 + g * x * z",
              "1 + x + g + x:g", "1 + (g + h + x)^2",
              "0 + x + z + x:z", "0 + g", "0 + g + x + g:x", "0 + g * h", "0 + x + g + x:g")
  # The exchangeable units (one SD, uncorrelated coordinates) of a block whose
  # factors all have one mean-difference or orthonormal contrast: one per term
  # with a factor coded by that contrast. R coding of a block without an
  # intercept codes its first factor by level indicators in its first term
  # (here the factor's main effect), which is then no unit. A us() block with
  # two or more units of two or more columns is refused.
  n_units <- function(block, coding){
    formula_terms <- stats::terms(stats::as.formula(paste("~", block)))
    factor_terms <- sum(colSums(attr(formula_terms, "factors")[intersect(c("g", "h"),
      rownames(attr(formula_terms, "factors"))), , drop = FALSE]) > 0L)
    factor_terms - (coding == "R" && attr(formula_terms, "intercept") == 0L && factor_terms > 0L)
  }
  problems <- expectation_problems({
    for(contrast in .rc_contrasts){
      for(block in blocks){
        formula_rhs <- stats::as.formula(paste("~", block))
        factors <- intersect(c("g", "h"), all.vars(formula_rhs))
        codings <- stats::setNames(rep(contrast, length(factors)), factors)
        no_intercept_factor <- attr(stats::terms(formula_rhs), "intercept") == 0L && length(factors) > 0L
        for(structure in c("id", "diag", "us")){
          for(coding in c("declared", "R")){
            formula <- .rc_block_formula(structure, block)
            attr(formula, "coding") <- coding
            info <- paste(contrast, structure, coding, block)
            refused <- structure == "us" && contrast %in% c("meandif", "orthonormal") &&
              n_units(block, coding) >= 2L
            if(refused){
              refusal <- expect_error(.rc_compile(formula, contrasts = if(length(codings)) codings, data = data),
                class = "BayesTools_random_effects_exchangeable_units_unavailable", info = info)
              expect_identical(refusal$reason, "several_correlated_units", info = info)
              next
            }
            random_term <- .rc_block(.rc_compile(formula, contrasts = if(length(codings)) codings, data = data))
            # the design of BayesTools 0.5.0, the design of stats::model.matrix()
            # of the written block formula, and the expected design of the coding
            reference_050 <- .rc_050_design(formula_rhs, data, if(length(codings)) codings)
            reference_R <- stats::model.matrix(formula_rhs, data,
              contrasts.arg = if(length(codings)) .rc_contrasts_arg(data, codings))
            expected <- if(coding == "declared") reference_050 else reference_R
            expect_equal(.rc_values(random_term$model_matrix), .rc_values(expected), tolerance = 0, info = info)
            expect_identical(random_term$raw_column_names, colnames(expected), info = info)
            expect_identical(as.integer(random_term$assign), as.integer(attr(expected, "assign")), info = info)
            # declared coding of a complete block is the design of 0.5.0; R coding
            # differs from it only without a block intercept, where R codes the
            # first factor by level indicators (the same values as an
            # independent contrast, with R's names)
            expect_identical(identical(.rc_values(reference_R), .rc_values(reference_050)),
              !no_intercept_factor || contrast == "independent", info = info)
            expect_identical(identical(colnames(reference_R), colnames(reference_050)),
              !no_intercept_factor, info = info)
          }
        }
      }
    }
  })
  expect_identical(problems, character())
})

test_that("R coding of a block reproduces stats::model.matrix() of the written block formula", {

  data <- .rc_data()
  problems <- expectation_problems({
    for(contrast in .rc_contrasts){
      for(block in c("1 + g + g:x", "1 + g:x", "1 + g:h", "1 + g + g:h", "0 + g", "0 + g:x",
                     "0 + g + g:x", "0 + x + g")){
        formula_rhs <- stats::as.formula(paste("~", block))
        factors <- intersect(c("g", "h"), all.vars(formula_rhs))
        codings <- stats::setNames(rep(contrast, length(factors)), factors)
        formula <- R_coded(.rc_block_formula("diag", block))
        info <- paste(contrast, block)
        random_term <- .rc_block(.rc_compile(formula, contrasts = codings, data = data))
        direct <- stats::model.matrix(formula_rhs, data, contrasts.arg = .rc_contrasts_arg(data, codings))
        expect_equal(.rc_values(random_term$model_matrix), .rc_values(direct), tolerance = 0, info = info)
        expect_identical(as.integer(random_term$assign), as.integer(attr(direct, "assign")), info = info)
        # with a block intercept, this is the design of BayesTools 0.5.0
        if(startsWith(block, "1")){
          reference <- .rc_050_design(formula_rhs, data, codings)
          expect_identical(random_term$raw_column_names, colnames(reference), info = info)
          expect_equal(.rc_values(random_term$model_matrix), .rc_values(reference), tolerance = 0, info = info)
        }
      }
    }
  })
  expect_identical(problems, character())

  # without a block intercept, R codes the first factor by level indicators,
  # whatever the block contrast, and its SD prior applies to those levels
  for(contrast in .rc_contrasts){
    compiled <- .rc_compile(R_coded(~ 1 + us(0 + g | id)), contrasts = c(g = contrast))
    random_term <- .rc_block(compiled)
    expect_identical(random_term$raw_column_names, c("ga", "gb", "gc"), info = contrast)
    expect_identical(random_term$factor_codes, matrix(2L, 1L, 1L, dimnames = list("g", "g")), info = contrast)
    sd_prior <- compiled$prior_list$mu__xREx__id_g
    expect_identical(attr(sd_prior, "factor_contrasts"), c(g = "contr.independent"), info = contrast)
    expect_identical(unname(random_term$sd_parameter_names),
      paste0("mu__xREx__id_g[", 1:3, "]"), info = contrast)
  }
  # declared coding keeps the block contrast (as BayesTools 0.5.0 did)
  declared <- .rc_block(.rc_compile(~ 1 + us(0 + g | id), contrasts = c(g = "treatment")))
  expect_identical(declared$raw_column_names, c("gb", "gc"))
})

test_that("structured blocks own their index in both codings", {

  data <- .rc_data()
  data$t <- rep(1:3, length.out = nrow(data))
  data$time <- as.numeric(data$t) * 1.5
  normal <- prior("normal", list(0, 1))
  fields <- c("model_matrix", "raw_column_names", "column_names", "assign", "contrasts",
              "contrast_matrices", "contrast_owner", "xlevels", "sd_parameter_names",
              "structured_index", "car", "structure", "n_columns")
  for(block in c("cs(g | id)", "hcs(g | id)", "ar1(t | id)", "har(t | id)", "car(time | id)",
                 "cs(g + h | id)")){
    formula <- stats::as.formula(paste("~ 1 +", block))
    declared <- .rc_compile(formula, data = data, prior_list = list(intercept = normal))
    R_mode <- .rc_compile(R_coded(formula), data = data, prior_list = list(intercept = normal))
    declared_term <- .rc_block(declared)
    expect_identical(declared_term[fields], .rc_block(R_mode)[fields], info = block)
    expect_identical(declared$prior_list, R_mode$prior_list, info = block)
    expect_identical(declared$formula_syntax, R_mode$formula_syntax, info = block)
    expect_null(declared_term$factor_codes)
    expect_false("factor_codes" %in% names(declared_term))
  }
  # the index is coded by one indicator per level (the design of BayesTools 0.5.0)
  cs_term <- .rc_block(.rc_compile(~ 1 + cs(g | id), data = data))
  expect_identical(cs_term$raw_column_names, c("ga", "gb", "gc"))
  expect_equal(.rc_values(cs_term$model_matrix), .rc_values(stats::model.matrix(~ 0 + g, data)), tolerance = 0)

  # their refusals are the same in both codings
  refusals <- list(
    list(~ 1 + cs(1 + g | id), NULL),
    list(~ 1 + ar1(g + h | id), NULL),
    list(~ 1 + cs(g | id), c(g = "treatment"))
  )
  for(case in refusals){
    messages <- vapply(list(case[[1L]], R_coded(case[[1L]])), function(formula){
      conditionMessage(tryCatch(.rc_compile(formula, data = data, contrasts = case[[2L]]),
        error = identity))
    }, character(1))
    expect_identical(messages[[1L]], messages[[2L]], info = deparse(case[[1L]]))
    expect_false(startsWith(messages[[1L]], "Internal error"), info = deparse(case[[1L]]))
  }
})

test_that("the term metadata of a declared omitted-term block follows its codes", {

  data <- .rc_data()
  levels_g <- c("a", "b", "c")
  for(contrast in c("treatment", "meandif", "orthonormal", "independent")){
    compiled <- .rc_compile(~ 1 + diag(1 + g + g:x | id), contrasts = c(g = contrast), data = data)
    random_term <- .rc_block(compiled)
    slope_prior <- compiled$prior_list$mu__xREx__id_g__xXx__x
    expect_identical(random_term$factor_codes["g", "g:x"], if(contrast == "independent") 2L else 1L,
      info = contrast)
    if(contrast %in% c("meandif", "orthonormal")){
      # one exchangeable unit with one scalar SD for each of g and g:x
      expect_identical(unname(random_term$sd_parameter_names),
        c("mu__xREx__id_intercept", rep("mu__xREx__id_g", 2L), rep("mu__xREx__id_g__xXx__x", 2L)),
        info = contrast)
      expect_identical(unname(random_term$sd_leaves$leaf_terms), c("intercept", "g", "g__xXx__x"),
        info = contrast)
      # the compiled units: the g and g:x contrast columns, each with the
      # hand-built basis of the contrast on the level cells
      compiled_units <- random_term$sd_leaves$units
      expect_length(compiled_units, 2L)
      expect_identical(lapply(compiled_units, `[[`, "columns"), list(2:3, 4:5), info = contrast)
      expect_identical(vapply(compiled_units, `[[`, character(1), "term"), c("g", "g__xXx__x"),
        info = contrast)
      expect_identical(compiled_units[[2L]]$cells, paste0("g[", levels_g, "]__xXx__x"), info = contrast)
      for(unit in compiled_units){
        expect_equal(unname(unit$weights), unname(.rc_contrast_matrix(levels_g, contrast)),
          tolerance = 1e-14, info = contrast)
      }
      # the unit columns of g:x are the hand-built contrast columns times x
      expect_equal(unname(random_term$model_matrix[, compiled_units[[2L]]$columns]),
        .rc_term_columns(data, c("g", "x"), c(g = contrast)), tolerance = 1e-14, info = contrast)
    }else{
      # treatment: the slopes of the non-reference levels; independent: one per level
      expected_levels <- if(contrast == "treatment") c("b", "c") else levels_g
      expect_identical(attr(slope_prior, "factor_contrasts"), c(g = paste0("contr.", contrast)),
        info = contrast)
      expect_identical(attr(slope_prior, "level_names"), list(g = levels_g), info = contrast)
      expect_equal(attr(slope_prior, "factor_design"), unname(.rc_contrast_matrix(levels_g, contrast)),
        tolerance = 0, ignore_attr = TRUE, info = contrast)
      leaf_terms <- unname(random_term$sd_leaves$leaf_terms)
      expect_identical(leaf_terms[grepl("__xXx__", leaf_terms, fixed = TRUE)],
        paste0("g[", expected_levels, "]__xXx__x"), info = contrast)
    }
  }

  # an interaction-only block of two treatment factors: (K-1)(H-1) cells
  compiled <- .rc_compile(~ 1 + diag(1 + g:h | id), data = data)
  cells <- compiled$prior_list$mu__xREx__id_g__xXx__h
  expect_identical(attr(cells, "factor_contrasts"), c(g = "contr.treatment", h = "contr.treatment"))
  expect_identical(unname(.rc_block(compiled)$sd_leaves$leaf_terms[-1L]),
    c("g[b]__xXx__h[v]", "g[c]__xXx__h[v]", "g[b]__xXx__h[w]", "g[c]__xXx__h[w]"))
  # R coding records the level-indicator factors as independent (0.5.0)
  R_cells <- .rc_compile(R_coded(~ 1 + diag(1 + g:h | id)), data = data)$prior_list$mu__xREx__id_g__xXx__h
  expect_identical(attr(R_cells, "factor_contrasts"), c(g = "contr.independent", h = "contr.independent"))

  # a us() block that is one mean-difference unit (g:x without g and x) is
  # its diagonal block
  unit_block <- .rc_block(.rc_compile(~ 1 + us(0 + g:x | id), contrasts = c(g = "meandif"), data = data))
  expect_identical(unit_block$structure, "diag")
  expect_identical(unit_block$formula_structure, "us")
  expect_identical(unname(unit_block$sd_parameter_names), rep("mu__xREx__id_g__xXx__x", 2L))
})

test_that("the declared-coding notice lists random-coefficient blocks with the fixed-effect terms", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")
  zero_sd <- prior("spike", list(0))

  messages <- .rc_messages(JAGS_formula(~ 1 + g + g:x + diag(1 + g + g:x | id) + us(0 + h | id2),
    "mu", transform(data, id2 = id), list(intercept = normal, g = treatment, "g:x" = treatment),
    prior_random = prior_random(id = random_block(sd = .rc_sd_prior()),
      id2 = random_block(sd = .rc_sd_prior()))))
  expect_length(messages, 1L)
  expect_s3_class(messages[[1L]], c("BayesTools_formula_reference_zero", "BayesTools_formula_message",
    "message", "condition"), exact = TRUE)
  expect_identical(conditionMessage(messages[[1L]]), paste0(
    "Formula for 'mu': ",
    "'g:x' codes 'g' by treatment contrasts and the formula has no term 'x', so the 'x' coefficient of the reference level 'a' is fixed at zero; ",
    "in random-effect block 'id', 'g:x' codes 'g' by treatment contrasts and the block has no term 'x', so the 'x' coefficient of the reference level 'a' has no random effect; ",
    "in random-effect block 'id2', 'h' is coded by treatment contrasts and the block has no intercept, so the reference level 'u' has no random effect. ",
    "Use prior_factor(contrast = \"independent\") for 'g:x' to obtain one coefficient per level, ",
    "random_block(contrasts = c(g = \"independent\")) for block 'id' and ",
    "random_block(contrasts = c(h = \"independent\")) for block 'id2' to obtain one random coefficient per level, ",
    "or R's coding via attr(formula, \"coding\") <- \"R\".\n"
  ))
  expect_identical(messages[[1L]]$terms, "g:x")
  expect_identical(messages[[1L]]$blocks, c("id", "id2"))
  expect_identical(messages[[1L]]$predictors, c("g", "h"))

  # a block alone, with the factor coefficients of a two-factor interaction
  messages <- .rc_messages(JAGS_formula(~ 1 + diag(1 + g:h | id), "mu", data, list(intercept = normal),
    prior_random = .rc_random()))
  expect_length(messages, 1L)
  expect_identical(conditionMessage(messages[[1L]]), paste0(
    "Formula for 'mu': ",
    "in random-effect block 'id', 'g:h' codes 'g' by treatment contrasts and the block has no term 'h', so the 'h' coefficients of the reference level 'a' have no random effect; ",
    "in random-effect block 'id', 'g:h' codes 'h' by treatment contrasts and the block has no term 'g', so the 'g' coefficients of the reference level 'u' have no random effect. ",
    "Use random_block(contrasts = c(g = \"independent\", h = \"independent\")) for block 'id' to obtain one random coefficient per level, ",
    "or R's coding via attr(formula, \"coding\") <- \"R\".\n"
  ))
  expect_identical(messages[[1L]]$terms, character())

  # no message for independent or other block contrasts, R coding, zero SDs,
  # complete blocks, structured blocks, or recompilation for an existing fit
  quiet <- list(
    list(~ 1 + diag(1 + g + g:x | id), .rc_random(c(g = "independent"))),
    list(~ 1 + diag(1 + g + g:x | id), .rc_random(c(g = "meandif"))),
    list(R_coded(~ 1 + diag(1 + g + g:x | id)), .rc_random()),
    list(R_coded(~ 1 + us(0 + g | id)), .rc_random()),
    list(~ 1 + diag(1 + g + g:x | id), .rc_random(terms = list("g:x" = zero_sd))),
    list(~ 1 + id(0 + g | id), prior_random(id = random_block(sd = zero_sd))),
    list(~ 1 + diag(1 + g * x | id), .rc_random()),
    list(~ 1 + cs(g | id), .rc_random())
  )
  for(case in quiet){
    expect_length(.rc_messages(JAGS_formula(case[[1L]], "mu", data, list(intercept = normal),
      prior_random = case[[2L]])), 0L)
  }
  expect_length(.rc_messages(.bt_without_formula_notice(JAGS_formula(~ 1 + diag(1 + g + g:x | id),
    "mu", data, list(intercept = normal), prior_random = .rc_random()))), 0L)
})

# A fit whose draws are given values of the monitored coordinates of a
# compiled formula with one block monitoring its group coefficients.
.rc_coefficient_fit <- function(compiled, n_draws = 3L){

  random_term <- .rc_block(compiled)
  coefficient_names <- .bt_random_effect_coefficient_names(random_term,
    random_term$n_groups, random_term$n_columns)
  sd_names <- unique(random_term$sd_parameter_names)
  fixed_names <- names(compiled$prior_list)[!grepl("xREx", names(compiled$prior_list), fixed = TRUE)]
  columns <- c(fixed_names, sd_names, as.vector(coefficient_names))
  set.seed(4)
  draws <- matrix(stats::rnorm(n_draws * length(columns)), n_draws,
    dimnames = list(NULL, columns))
  draws[, sd_names] <- abs(draws[, sd_names]) + 0.2
  fit <- coda::mcmc(draws)
  attr(fit, "formula_design") <- list(mu = compiled$formula_design)
  list(fit = fit, draws = draws, coefficients = coefficient_names, sd_names = sd_names,
       random_term = random_term)
}

test_that("prediction and marginal covariance of a declared omitted-term block follow its design", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  newdata <- data.frame(
    g  = factor(c("a", "c", "b", "a", "c"), levels = c("a", "b", "c")),
    id = factor(c("s2", "s4", "s1", "new", "new")),
    x  = c(0.5, -1, 2, 1, -0.7)
  )
  for(contrast in c("treatment", "meandif")){
    compiled <- .rc_compile(~ 1 + x + diag(1 + g + g:x | id), contrasts = c(g = contrast), data = data,
      prior_list = list(intercept = normal, x = normal),
      prior_random = .rc_random(c(g = contrast),
        monitor = random_monitor(latent = FALSE, coefficients = TRUE, correlation = FALSE)))
    setup <- .rc_coefficient_fit(compiled)
    C <- .rc_contrast_matrix(levels(data$g), contrast)[as.integer(newdata$g), , drop = FALSE]
    Z <- cbind(1, C, C * newdata$x)
    expect_equal(.rc_values(.bt_random_effect_prediction_data(setup$random_term, newdata,
      allow_new_groups = TRUE)$model_matrix), .rc_values(Z), tolerance = 1e-14, info = contrast)

    # conditional: each fitted group's coefficients; new groups contribute zero
    prediction <- JAGS_predict_formula(setup$fit, "mu", data = newdata, components = TRUE,
      new_levels = "zero")
    group <- match(as.character(newdata$id), levels(data$id))
    manual <- vapply(seq_len(nrow(setup$draws)), function(draw){
      vapply(seq_len(nrow(newdata)), function(row){
        if(is.na(group[row])) return(0)
        sum(Z[row, ] * setup$draws[draw, setup$coefficients[group[row], ]])
      }, numeric(1))
    }, numeric(nrow(newdata)))
    expect_equal(unname(prediction$random), manual, tolerance = 1e-12, info = contrast)

    # marginal: Z G Z' within groups, with G the diagonal of the SD draws
    marginal <- JAGS_predict_formula(setup$fit, "mu", data = newdata, formula_target = "marginal",
      new_levels = "sample")
    covariance <- random_effects_marginal_vcov(setup$fit, parameter = "mu", data = newdata,
      new_levels = "sample")
    for(draw in seq_len(nrow(setup$draws))){
      G <- diag(setup$draws[draw, setup$random_term$sd_parameter_names]^2)
      expected <- Z %*% G %*% t(Z) * outer(as.character(newdata$id), as.character(newdata$id), "==")
      expect_equal(unname(covariance$samples[draw, , ]), unname(expected), tolerance = 1e-12,
        info = paste(contrast, draw))
      expect_equal(unname(marginal$vcov$samples[draw, , ]), unname(expected), tolerance = 1e-12,
        info = paste(contrast, draw))
    }
  }

  # a new level drawn from the block prior has no slope at the reference
  # level of a treatment-coded g:x whose block omits x
  compiled <- .rc_compile(~ 1 + diag(0 + g:x | id), data = data,
    prior_random = .rc_random(monitor = random_monitor(latent = FALSE, coefficients = TRUE,
      correlation = FALSE)))
  setup <- .rc_coefficient_fit(compiled)
  sampled <- JAGS_predict_formula(setup$fit, "mu", data = data.frame(
    g = factor(c("a", "b"), levels = c("a", "b", "c")), id = factor(c("new", "new")), x = c(2, 2)),
    components = TRUE, new_levels = "sample", seed = 3)
  expect_identical(unname(sampled$random[1L, ]), rep(0, nrow(setup$draws)))
  expect_true(all(sampled$random[2L, ] != 0))
})

test_that("standardized slopes of declared omitted-term blocks unscale exactly or refuse", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  m <- mean(data$x)
  s <- stats::sd(data$x)
  original <- data
  for(contrast in c("treatment", "meandif")){
    for(structure in c("diag", "us")){
      if(structure == "us" && contrast == "meandif") next
      formula <- stats::as.formula(paste0("~ 1 + x + ", structure, "(1 + g + g:x | id)"))
      compiled <- .rc_compile(formula, contrasts = c(g = contrast), data = data,
        prior_list = list(intercept = normal, x = normal), formula_scale = list(x = TRUE))
      random_term <- .rc_block(compiled)
      group <- .random_sd_column_unscale_groups(unique(random_term$sd_parameter_names),
        compiled$formula_scale, "mu")[[1L]]
      A <- .random_sd_unscale_matrix(group$column_terms, compiled$formula_scale, "mu",
        random_term, compiled$formula_design$source_data)
      # the original-scale coefficients A u reproduce the standardized
      # contributions on every row
      C <- .rc_contrast_matrix(levels(data$g), contrast)[as.integer(data$g), , drop = FALSE]
      Z_standardized <- cbind(1, C, C * (data$x - m) / s)
      Z_original <- cbind(1, C, C * data$x)
      u <- c(0.4, -0.3, 0.7, 1.1, -0.6)
      expect_equal(drop(Z_original %*% (A %*% u)), drop(Z_standardized %*% u), tolerance = 1e-12,
        info = paste(contrast, structure))
    }
  }

  # without the main effect, centering needs the level columns of g the block
  # lacks: the design has no original-scale map, and the random-effect
  # summaries keep the documented name-paired map that drops the induced
  # level intercepts
  for(contrast in c("treatment", "meandif")){
    compiled <- .rc_compile(~ 1 + x + diag(1 + g:x | id), contrasts = c(g = contrast), data = data,
      prior_list = list(intercept = normal, x = normal), formula_scale = list(x = TRUE))
    random_term <- .rc_block(compiled)
    source_data <- compiled$formula_design$source_data
    refusal <- expect_error(.bt_formula_unscale_design_transform(
      .bt_random_effect_unscale_design_spec(random_term, source_data), compiled$formula_scale, "mu"),
      class = "BayesTools_formula_transform_unavailable")
    expect_identical(refusal$reason, "original_scale_not_representable", info = contrast)
    expect_true(.random_sd_block_drops_induced_terms(compiled$formula_scale, "mu", random_term,
      source_data), info = contrast)
    group <- .random_sd_column_unscale_groups(unique(random_term$sd_parameter_names),
      compiled$formula_scale, "mu")[[1L]]
    A <- .random_sd_unscale_matrix(group$column_terms, compiled$formula_scale, "mu", random_term, source_data)
    expect_equal(unname(diag(A)), c(1, rep(1 / s, 2L)), tolerance = 1e-14, info = contrast)
  }
})

test_that("blocks saved without codes are read with R's codes of the block formula with its intercept", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  newdata <- data.frame(g = factor(c("c", "a"), levels = c("a", "b", "c")),
    id = factor(c("s1", "s3")), x = c(2, -1))
  random <- .rc_random(monitor = random_monitor(latent = FALSE, coefficients = TRUE, correlation = FALSE))
  for(block in c("1 + g + g:x", "0 + g + g:x", "0 + g:x", "0 + g")){
    formula_rhs <- stats::as.formula(paste("~", block))
    formula <- .rc_block_formula("diag", block)
    # a block compiled as BayesTools 0.5.0 did: with the codes of its formula
    # with the intercept added back (through the internal rebuild state)
    legacy_codes <- attr(stats::terms(formula_add_intercept(formula_rhs)), "factors")
    storage.mode(legacy_codes) <- "integer"
    compiled <- suppressMessages(JAGS_formula_as_050(formula, "mu", data, list(intercept = normal),
      prior_random = random), classes = "BayesTools_formula_reference_zero")
    random_term <- .rc_block(compiled)
    expect_equal(.rc_values(random_term$model_matrix), .rc_values(.rc_050_design(formula_rhs, data, c(g = "treatment"))),
      tolerance = 0, info = block)
    stored <- compiled$formula_design
    stored$random_effects[[1L]]$factor_codes <- NULL
    expect_identical(.bt_random_term_factor_codes(stored$random_effects[[1L]]), legacy_codes, info = block)

    # prediction on new data reproduces the stored block
    setup <- .rc_coefficient_fit(compiled)
    legacy_fit <- setup$fit
    attr(legacy_fit, "formula_design") <- list(mu = stored)
    expect_identical(
      JAGS_predict_formula(legacy_fit, "mu", data = newdata, components = TRUE)$random,
      JAGS_predict_formula(setup$fit, "mu", data = newdata, components = TRUE)$random,
      info = block
    )

    # a bridge-sampling recompilation takes the stored codes of the block
    recompiled <- .bt_without_formula_notice(.bt_JAGS_formula_compile(
      formula, "mu", data, list(intercept = normal), prior_random = random,
      rebuild = .bt_formula_rebuild_state(formula, stored, "test")))
    expect_identical(.rc_block(recompiled)$model_matrix, random_term$model_matrix, info = block)
    expect_no_error(.bt_JAGS_bridge_validate_formula_random_design("mu", stored, recompiled$formula_design))
  }

  # the original-scale map of a stored block is rebuilt from its codes
  compiled <- .rc_compile(R_coded(~ 1 + x + diag(1 + g + g:x | id)), data = data,
    prior_list = list(intercept = normal, x = normal), formula_scale = list(x = TRUE))
  stored_term <- .rc_block(compiled)
  stored_term$factor_codes <- NULL
  group <- .random_sd_column_unscale_groups(unique(stored_term$sd_parameter_names),
    compiled$formula_scale, "mu")[[1L]]
  expect_identical(
    .random_sd_unscale_matrix(group$column_terms, compiled$formula_scale, "mu", stored_term,
      compiled$formula_design$source_data),
    .random_sd_unscale_matrix(group$column_terms, compiled$formula_scale, "mu", .rc_block(compiled),
      compiled$formula_design$source_data)
  )
  view <- .bt_formula_design_random_unscale_view(compiled$formula_design)
  expect_identical(view$random_effects[[1L]]$factor_codes, .rc_block(compiled)$factor_codes)
})

test_that("an omitted-term block has the columns of the complete block for its terms", {

  data <- .rc_data()
  for(contrast in .rc_contrasts){
    structures <- if(contrast %in% c("meandif", "orthonormal")) "diag" else c("diag", "us")
    for(structure in structures){
      omitted <- .rc_block(.rc_compile(.rc_block_formula(structure, "1 + g + g:x"),
        contrasts = c(g = contrast), data = data))
      complete <- .rc_block(.rc_compile(.rc_block_formula(structure, "1 + g * x"),
        contrasts = c(g = contrast), data = data))
      info <- paste(contrast, structure)
      # (an independent factor keeps the column names of BayesTools 0.5.0)
      for(label in c("g", "g:x")){
        expect_identical(.rc_values(.rc_term(omitted, label)), .rc_values(.rc_term(complete, label)),
          info = paste(info, label))
        if(contrast != "independent"){
          expect_identical(colnames(.rc_term(omitted, label)), colnames(.rc_term(complete, label)),
            info = paste(info, label))
        }
      }
    }
  }
  # us() with two units of a mean-difference factor is refused alike
  for(block in c("1 + g + g:x", "1 + g * x")){
    refusal <- expect_error(.rc_compile(.rc_block_formula("us", block), contrasts = c(g = "meandif"),
      data = data), class = "BayesTools_random_effects_exchangeable_units_unavailable")
    expect_identical(refusal$reason, "several_correlated_units", info = block)
  }
})

test_that("a block takes the coding of its formula, also from a random_effects_formula() object", {

  data <- .rc_data()
  random <- random_effects_formula(~ diag(1 + g + g:x | id))
  attr(random, "coding") <- "R"
  compiled <- .rc_compile(random, data = data)
  expect_identical(compiled$formula_design$coding, "R")
  expect_identical(ncol(.rc_term(.rc_block(compiled), "g:x")), 3L)
  declared <- .rc_compile(random_effects_formula(~ diag(1 + g + g:x | id)), data = data)
  expect_identical(ncol(.rc_term(.rc_block(declared), "g:x")), 2L)

})

test_that("logical predictors of a block keep the coding and refusals of BayesTools 0.5.0 in both codings", {

  data <- .rc_data()
  data$flag <- rep(c(TRUE, FALSE), length.out = nrow(data))
  for(coding in c("declared", "R")){
    as_coded <- if(coding == "R") R_coded else identity
    # the indicator coding of a logical in an interaction with a factor is
    # refused, as by BayesTools 0.5.0
    for(block in c("1 + flag:g", "0 + flag:g", "1 + flag + g:flag")){
      refusal <- expect_error(.rc_compile(as_coded(.rc_block_formula("diag", block)), data = data),
        class = "BayesTools_formula_transform_unavailable")
      expect_identical(refusal$reason, "logical_factor_interaction", info = paste(coding, block))
    }
    # other blocks code the logical as BayesTools 0.5.0 did: R's codes of the
    # block formula with its intercept (`flag:x` has the columns `flagFALSE:x`
    # and `flagTRUE:x`)
    for(block in c("1 + flag:x", "0 + flag:x", "0 + flag + flag:x", "0 + flag", "1 + flag * x",
                   "1 + flag + x")){
      formula_rhs <- stats::as.formula(paste("~", block))
      compiled <- .rc_block(.rc_compile(as_coded(.rc_block_formula("diag", block)), data = data))
      expected <- .rc_050_design(formula_rhs, data, NULL)
      expect_identical(compiled$raw_column_names, colnames(expected), info = paste(coding, block))
      expect_equal(.rc_values(compiled$model_matrix), .rc_values(expected), tolerance = 0,
        info = paste(coding, block))
    }
    flagged <- .rc_block(.rc_compile(as_coded(~ 1 + diag(1 + flag:x | id)), data = data))
    expect_identical(flagged$raw_column_names, c("(Intercept)", "flagFALSE:x", "flagTRUE:x"), info = coding)
  }
  # the factors of a block with a logical follow the coding: in
  # `0 + g + flag`, R coding codes 'g' by level indicators and the logical as
  # BayesTools 0.5.0 did
  declared <- .rc_block(.rc_compile(~ 1 + diag(0 + g + flag | id), data = data))
  R_block <- .rc_block(.rc_compile(R_coded(~ 1 + diag(0 + g + flag | id)), data = data))
  expect_identical(declared$raw_column_names, c("gb", "gc", "flagTRUE"))
  expect_identical(R_block$raw_column_names, c("ga", "gb", "gc", "flagTRUE"))
})

test_that("R coding of a block without an intercept gives an ordered factor level metadata or a classed refusal", {

  data <- .rc_data()
  ordered_sd <- prior_ordered(.rc_sd_prior(), allocation = c(0.4, 0.6))

  # an ordered SD prior keeps the ordered basis in declared coding; R coding
  # codes 'g' by level indicators, which replace the ordered basis
  declared <- .rc_block(.rc_compile(~ 1 + (0 + g || id), data = data,
    prior_random = prior_random(id = random_block(sd = ordered_sd))))
  expect_identical(declared$raw_column_names, c("g1", "g2"))
  refusal <- expect_error(.rc_compile(R_coded(~ 1 + (0 + g || id)), data = data,
    prior_random = prior_random(id = random_block(sd = ordered_sd))),
    class = "BayesTools_formula_transform_unavailable")
  expect_s3_class(refusal, "BayesTools_ordered_unavailable")
  expect_identical(refusal$reason, "indicator_coded_factor_prior")
  expect_identical(refusal$terms, "g")
  expect_identical(refusal$predictors, "g")
  expect_identical(refusal$block, "id")
  expect_identical(conditionMessage(refusal), paste0(
    "Ordered random-effect SD prior for 'g' requires the ordered basis of the contrast of 'g', but ",
    "R coding (attr(formula, \"coding\") <- \"R\") codes it by one indicator per level in ",
    "random-effect block 'id', which has no intercept. Use declared coding (the default without the ",
    "attribute) to keep the ordered basis, or a scalar SD prior."
  ))

  # `cumulative_levels` has one increment per level, as many as R coding's
  # level columns: binding the increments to the level SDs would be another
  # model, so R coding is refused alike, and declared coding keeps the
  # cumulative design of the levels
  levels_sd <- prior_ordered(.rc_sd_prior(), allocation = c(0.6, 0.3, 0.1), contrast = "cumulative_levels")
  declared <- .rc_block(.rc_compile(~ 1 + diag(0 + g | id), data = data,
    prior_random = prior_random(id = random_block(sd = levels_sd))))
  expect_equal(.rc_values(declared$model_matrix),
    .rc_values(contr.ordered_cumulative_levels(levels(data$g))[as.integer(data$g), , drop = FALSE]),
    tolerance = 0)
  refusal <- expect_error(.rc_compile(R_coded(~ 1 + diag(0 + g | id)), data = data,
    prior_random = prior_random(id = random_block(sd = levels_sd))),
    class = "BayesTools_formula_transform_unavailable")
  expect_s3_class(refusal, "BayesTools_ordered_unavailable")
  expect_identical(refusal$reason, "indicator_coded_factor_prior")
  expect_identical(refusal$terms, "g")
  expect_identical(refusal$block, "id")

  # a scalar SD of such a block: the metadata of its level columns
  compiled <- .rc_compile(R_coded(~ 1 + diag(0 + g | id)), contrasts = c(g = "cumulative"), data = data)
  random_term <- .rc_block(compiled)
  expect_identical(random_term$raw_column_names, c("ga", "gb", "gc"))
  expect_identical(unname(random_term$sd_leaves$leaf_terms), c("g[a]", "g[b]", "g[c]"))
  expect_identical(attr(compiled$prior_list$mu__xREx__id_g, "factor_contrasts"), c(g = "contr.independent"))
  # declared coding keeps the cumulative coordinates
  declared <- .rc_block(.rc_compile(~ 1 + diag(0 + g | id), contrasts = c(g = "cumulative"), data = data))
  expect_identical(declared$raw_column_names, c("g1", "g2"))
  expect_identical(unname(declared$sd_leaves$leaf_terms), c("g[b]", "g{2}"))

  # with a block intercept, R coding reproduces BayesTools 0.5.0, including its
  # numbered coordinates of an ordered factor coded by level indicators
  random_term <- .rc_block(.rc_compile(R_coded(~ 1 + diag(1 + g:x | id)), contrasts = c(g = "cumulative"),
    data = data))
  expect_identical(random_term$raw_column_names, c("(Intercept)", "ga:x", "gb:x", "gc:x"))
  expect_identical(unname(random_term$sd_leaves$leaf_terms),
    c("intercept", "g__xXx__x{1}", "g__xXx__x{2}", "g__xXx__x{3}"))
})

test_that("the block notice is decided from the resolved SDs of an allocation", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  allocated <- function(sd, weights = NULL){
    prior_random(id = random_block(), allocation = random_variance_allocation(
      "split", "id", sd = sd, weights = weights, target = "sd_component", scale = "mean_variance"))
  }
  notices <- function(prior_random){
    messages <- .rc_messages(JAGS_formula(~ 1 + diag(0 + g:h | id), "mu", data, list(intercept = normal),
      prior_random = prior_random))
    Filter(function(message) inherits(message, "BayesTools_formula_reference_zero"), messages)
  }
  # SDs fixed at zero directly or through the allocated total: no notice
  expect_length(notices(prior_random(id = random_block(sd = prior("point", list(0))))), 0L)
  expect_length(notices(allocated(prior("point", list(0)))), 0L)
  # a positive allocated total: the notice of the block
  positive <- notices(allocated(.rc_sd_prior()))
  expect_length(positive, 1L)
  expect_identical(positive[[1L]]$blocks, "id")
  expect_identical(positive[[1L]]$predictors, c("g", "h"))
  expect_length(notices(prior_random(id = random_block(sd = .rc_sd_prior()))), 1L)
})

test_that("allocation weights of another dimension than the resolved SD components are refused with the counts", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  allocated <- function(K){
    prior_random(id = random_block(), allocation = random_variance_allocation(
      "split", "id", sd = .rc_sd_prior(), weights = prior("dirichlet", list(alpha = rep(1, K))),
      target = "sd_component", scale = "mean_variance"))
  }
  compile <- function(formula, K, data = .rc_data()){
    suppressMessages(JAGS_formula(formula, "mu", data, list(intercept = normal), prior_random = allocated(K)),
      classes = "BayesTools_formula_reference_zero")
  }
  dimension <- function(resolved, supplied, remedy){
    paste0(
      "The Dirichlet allocation dimension must match the number of targeted random-effect terms. ",
      "Random-effect block 'id' resolves ", resolved, " SD component(s), but the allocation weights have ",
      supplied, ". ", remedy
    )
  }
  # declared coding resolves (K-1)(H-1) = 4 components of the nine level
  # cells that BayesTools 0.5.0 and R coding allocate: nine weights are
  # refused with R coding as a change of mode alone
  refusal <- expect_error(compile(~ 1 + diag(0 + g:h | id), 9L),
    class = "BayesTools_random_allocation_dimension_mismatch")
  expect_s3_class(refusal, "BayesTools_random_effects_error")
  # a plain error in BayesTools 0.5.0
  expect_s3_class(refusal, "simpleError")
  expect_identical(refusal$block, "id")
  expect_equal(c(refusal$supplied, refusal$resolved), c(9, 4))
  expect_identical(conditionMessage(refusal), dimension(4, 9, paste0(
    "Declared coding of a term without its lower-order term gives 4 SD component(s): supply 4 ",
    "allocation weights, or use R coding (attr(formula, \"coding\") <- \"R\"), which gives 9 SD ",
    "components, as many as the supplied weights."
  )))
  # both remedies compile
  expect_length(.rc_block(compile(~ 1 + diag(0 + g:h | id), 4L))$sd_binding$allocations[[1L]]$leaf_names, 4L)
  expect_length(.rc_block(compile(R_coded(~ 1 + diag(0 + g:h | id)), 9L))$sd_binding$allocations[[1L]]$leaf_names, 9L)
  # eight weights match neither coding: R coding is named with its number
  refusal <- expect_error(compile(~ 1 + diag(0 + g:h | id), 8L),
    class = "BayesTools_random_allocation_dimension_mismatch")
  expect_equal(c(refusal$supplied, refusal$resolved), c(8, 4))
  expect_identical(conditionMessage(refusal), dimension(4, 8, paste0(
    "Declared coding of a term without its lower-order term gives 4 SD component(s): supply 4 ",
    "allocation weights, or supply 9 allocation weights with R coding (attr(formula, \"coding\") <- ",
    "\"R\"), which gives 9 SD components."
  )))
  expect_error(compile(R_coded(~ 1 + diag(0 + g:h | id)), 8L),
    class = "BayesTools_random_allocation_dimension_mismatch")
  # with two levels each, declared coding resolves a single SD component,
  # which takes no allocation; R coding allocates the four level cells
  two_levels <- .rc_data()
  two_levels <- two_levels[two_levels$g != "c" & two_levels$h != "w", ]
  two_levels$g <- droplevels(two_levels$g)
  two_levels$h <- droplevels(two_levels$h)
  refusal <- expect_error(compile(~ 1 + diag(0 + g:h | id), 4L, data = two_levels),
    class = "BayesTools_random_allocation_dimension_mismatch")
  expect_identical(refusal$block, "id")
  expect_equal(c(refusal$supplied, refusal$resolved), c(4, 1))
  expect_identical(conditionMessage(refusal), dimension(1, 4, paste0(
    "A single SD component takes no allocation (SD-component variance allocation requires at least ",
    "two resolved SD components). Declared coding of a term without its lower-order term gives 1 SD ",
    "component(s): use R coding (attr(formula, \"coding\") <- \"R\"), which gives 4 SD components, as ",
    "many as the supplied weights."
  )))
  expect_length(.rc_block(compile(R_coded(~ 1 + diag(0 + g:h | id)), 4L, data = two_levels))$sd_binding$
    allocations[[1L]]$leaf_names, 4L)
  # without declared coding of an omitted term, the counts only
  refusal <- expect_error(compile(R_coded(~ 1 + diag(0 + g:h | id)), 4L),
    class = "BayesTools_random_allocation_dimension_mismatch")
  expect_identical(conditionMessage(refusal), paste0(
    "The Dirichlet allocation dimension must match the number of targeted random-effect terms. ",
    "Random-effect block 'id' resolves 9 SD component(s), but the allocation weights have 4."
  ))
  refusal <- expect_error(compile(~ 1 + diag(1 + g * h | id), 3L),
    class = "BayesTools_random_allocation_dimension_mismatch")
  expect_no_match(conditionMessage(refusal), "Declared coding", fixed = TRUE)
})

test_that("several correlated units of one term are refused with the remedies of one term", {

  data <- .rc_data()
  units_error <- "BayesTools_random_effects_exchangeable_units_unavailable"
  one_term <- function(remedy_R, units = "'g:h[v]', 'g:h[w]'", remedy_exchangeable = TRUE){
    paste0(
      "Correlations of random-effect block 'id' are unavailable: structure 'us' correlates several ",
      "exchangeable units of one term (", units, "), which crosses a meandif or orthonormal ",
      "factor with three or more levels with a factor of another coding and has one unit per column ",
      "of that coding, and correlated units are not implemented. Use structure 'diag', or another ",
      "block contrast (random_block(contrasts = )): contr.treatment or contr.independent for the ",
      "meandif or orthonormal factors",
      if(remedy_exchangeable) ", or a meandif or orthonormal contrast for every factor of the term",
      if(remedy_R) ", or R coding (attr(formula, \"coding\") <- \"R\"), which codes the block as BayesTools 0.5.0 did",
      "."
    )
  }
  codings <- c(g = "meandif", h = "treatment")
  # the units of one term cannot be placed in separate blocks; R coding gives
  # the design of BayesTools 0.5.0 (level cells), which compiles
  for(block in c("1 + g:h", "0 + g:h")){
    refusal <- expect_error(.rc_compile(.rc_block_formula("us", block), contrasts = codings, data = data),
      class = units_error)
    expect_identical(refusal$reason, "several_correlated_units", info = block)
    expect_identical(conditionMessage(refusal), one_term(TRUE), info = block)
    R_block <- .rc_block(.rc_compile(R_coded(.rc_block_formula("us", block)), contrasts = codings, data = data))
    expect_identical(R_block$raw_column_names,
      colnames(.rc_050_design(stats::as.formula(paste("~", block)), data, codings)), info = block)
  }
  # R coding of `0 + h + g:h` (whose term R writes `h:g`) is not the design of
  # 0.5.0 and is not named; a meandif `h` would make `h` a unit besides
  # `h:g`, so that contrast is not named either
  refusal <- expect_error(.rc_compile(~ 1 + us(0 + h + g:h | id), contrasts = codings, data = data),
    class = units_error)
  expect_identical(conditionMessage(refusal), one_term(FALSE, "'h[v]:g', 'h[w]:g'", remedy_exchangeable = FALSE))
  expect_error(.rc_compile(~ 1 + us(0 + h + g:h | id), contrasts = c(g = "meandif", h = "meandif"),
    data = data), class = units_error)
  expect_no_error(.rc_compile(~ 1 + us(0 + h + g:h | id), contrasts = c(g = "treatment", h = "treatment"),
    data = data))

  # `1 + g + g:h` with treatment `g` and meandif `h`: R coding codes `g` by
  # level indicators in `g:h`, which gives three units (refused, as by
  # BayesTools 0.5.0), and a meandif `g` makes `g` a unit besides `g:h`, so
  # neither is named; a treatment `h` and diag() compile
  codings <- c(g = "treatment", h = "meandif")
  refusal <- expect_error(.rc_compile(~ 1 + us(1 + g + g:h | id), contrasts = codings, data = data),
    class = units_error)
  expect_identical(refusal$reason, "several_correlated_units")
  expect_identical(conditionMessage(refusal), one_term(FALSE, "'g[b]:h', 'g[c]:h'", remedy_exchangeable = FALSE))
  refusal <- expect_error(.rc_compile(R_coded(~ 1 + us(1 + g + g:h | id)), contrasts = codings, data = data),
    class = units_error)
  expect_length(refusal$terms, 3L)
  expect_error(.rc_compile(~ 1 + us(1 + g + g:h | id), contrasts = c(g = "meandif", h = "meandif"),
    data = data), class = units_error)
  expect_no_error(.rc_compile(~ 1 + us(1 + g + g:h | id), contrasts = c(g = "treatment", h = "treatment"),
    data = data))
  expect_no_error(.rc_compile(~ 1 + diag(1 + g + g:h | id), contrasts = codings, data = data))
  # units of several terms keep the released wording
  refusal <- expect_error(.rc_compile(~ 1 + us(1 + g + g:x | id), contrasts = c(g = "meandif"), data = data),
    class = units_error)
  expect_identical(refusal$reason, "several_correlated_units")
  expect_identical(conditionMessage(refusal), paste0(
    "Correlations of random-effect block 'id' are unavailable: structure 'us' correlates several ",
    "meandif or orthonormal factor terms with three or more levels ('g', 'g:x'), each of which is one ",
    "exchangeable unit, and correlated units are not implemented. Use structure 'diag', place the ",
    "terms in separate blocks, or code the factors with contr.treatment or contr.independent."
  ))
  # and are accepted with R coding (the level slopes of BayesTools 0.5.0) or diag()
  expect_identical(ncol(.rc_block(.rc_compile(R_coded(~ 1 + us(1 + g + g:x | id)), contrasts = c(g = "meandif"),
    data = data))$model_matrix), 6L)
  expect_identical(ncol(.rc_block(.rc_compile(~ 1 + diag(1 + g + g:x | id), contrasts = c(g = "meandif"),
    data = data))$model_matrix), 5L)
})

# Removes the coding fields of this version from every copy of the formula
# metadata of a fit or draws: the mode and codes of the designs, the codes of
# their random-coefficient blocks, and the codes of the unscaling
# specifications of the designs' and the object's formula scales (the state
# BayesTools 0.5.0 saved).
.rc_legacy_state <- function(x){

  strip_scale <- function(scale){
    spec <- attr(scale, "unscale_design", exact = TRUE)
    if(is.list(spec)){
      spec$factor_codes <- NULL
      attr(scale, "unscale_design") <- spec
    }
    scale
  }
  designs <- attr(x, "formula_design", exact = TRUE)
  for(parameter in names(designs)){
    designs[[parameter]]$coding <- NULL
    designs[[parameter]]$factor_codes <- NULL
    for(random_i in seq_along(designs[[parameter]]$random_effects)){
      designs[[parameter]]$random_effects[[random_i]]$factor_codes <- NULL
    }
    if(!is.null(designs[[parameter]]$formula_scale)){
      designs[[parameter]]$formula_scale <- strip_scale(designs[[parameter]]$formula_scale)
    }
  }
  attr(x, "formula_design") <- designs
  scales <- attr(x, "formula_scale", exact = TRUE)
  for(parameter in names(scales)){
    if(!is.null(scales[[parameter]])){
      scales[[parameter]] <- strip_scale(scales[[parameter]])
    }
  }
  if(!is.null(scales)){
    attr(x, "formula_scale") <- scales
  }
  x
}

# Prior draws carrying the finalized design of 'formula' compiled with the
# coding of BayesTools 0.5.0 (the internal legacy rebuild: R's codes of the
# formula and of each block formula with the intercept added), as a fit does.
.rc_legacy_draws <- function(formula, priors, data, formula_scale, prior_random){

  compiled <- .bt_JAGS_formula_compile(formula, "mu", data, priors, formula_scale = formula_scale,
    prior_random = prior_random,
    rebuild = list(coding = "legacy", supplied = NULL, context = "test", parameter = "mu"))
  draws <- .generate_prior_sample_matrix(compiled$prior_list, 4L, seed = 1)
  attr(draws, "formula_design") <- list(mu = compiled$formula_design)
  JAGS_formula_draws(draws, formula, "mu", data, priors, formula_scale = formula_scale,
    prior_random = prior_random)
}

test_that("bridge sampling rebuilds random blocks saved by BayesTools 0.5.0 from plain formulas and wrappers", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  random <- .rc_random()
  cases <- list(
    # neither coding reproduces this block: 'g' by its contrast, 'g:x' by levels
    list(formula = ~ 1 + us(0 + g + g:x | id), block = ~ 0 + g + g:x, priors = list(intercept = normal), scale = NULL,
         columns = c("gb", "gc", "ga:x", "gb:x", "gc:x"), accepted = character()),
    # a scaled block (x is standardized in the block only)
    list(formula = ~ 1 + us(0 + g + g:x | id), block = ~ 0 + g + g:x, priors = list(intercept = normal),
         scale = list(x = TRUE), columns = c("gb", "gc", "ga:x", "gb:x", "gc:x"), accepted = character()),
    # R coding of a block with an intercept is the coding of 0.5.0
    list(formula = ~ 1 + diag(1 + g + g:x | id), block = ~ 1 + g + g:x, priors = list(intercept = normal),
         scale = list(x = TRUE), columns = c("(Intercept)", "gb", "gc", "ga:x", "gb:x", "gc:x"),
         accepted = "R")
  )
  for(case in cases){
    info <- deparse(case$formula)
    saved <- .rc_legacy_state(.rc_legacy_draws(case$formula, case$priors, data, case$scale, random))
    design <- attr(saved, "formula_design")$mu
    stored_term <- design$random_effects[[1L]]
    expect_false(any(c("coding", "factor_codes") %in% names(design)), info = info)
    expect_false("factor_codes" %in% names(stored_term), info = info)
    expect_null(attr(design$formula_scale, "unscale_design")$factor_codes, info = info)
    expect_identical(stored_term$raw_column_names, case$columns, info = info)
    block_data <- data
    if(!is.null(case$scale)){
      block_data$x <- (data$x - mean(data$x)) / stats::sd(data$x)
    }
    expect_equal(.rc_values(stored_term$model_matrix),
      .rc_values(.rc_050_design(case$block, block_data, c(g = "treatment"))),
      tolerance = 1e-14, info = info)

    bridge_arguments <- function(formula){
      list(saved, list(mu = formula), list(mu = data), list(mu = case$priors),
        if(!is.null(case$scale)) list(mu = case$scale), list(mu = random))
    }
    stored_context <- .bt_JAGS_bridge_formula_context(saved, NULL, NULL, NULL, NULL, NULL)
    for(input in list(case$formula, random_effects_formula(case$formula))){
      input_info <- paste(info, class(input)[[1L]])
      # the public bridge formula context accepts the original inputs
      expect_identical(do.call(.bt_JAGS_bridge_formula_context, bridge_arguments(input)), stored_context,
        info = input_info)
      rebuilt <- do.call(.bt_JAGS_bridge_rebuild_formula_context, bridge_arguments(input))$formula_design_list$mu
      expect_identical(rebuilt$random_effects[[1L]]$model_matrix, stored_term$model_matrix, info = input_info)
      expect_identical(rebuilt$random_effects[[1L]]$factor_codes, .bt_random_term_factor_codes(stored_term),
        info = input_info)
      expect_identical(.bt_JAGS_bridge_formula_design_mismatches(list(mu = design), list(mu = rebuilt)),
        character(), info = input_info)
      # an explicit coding must give the stored codes of the block
      for(coding in c("declared", "R")){
        coded <- input
        coded <- .bt_formula_set_coding(coded, coding)
        if(coding %in% case$accepted){
          expect_identical(do.call(.bt_JAGS_bridge_formula_context, bridge_arguments(coded)), stored_context,
            info = paste(input_info, coding))
        }else{
          refusal <- expect_error(do.call(.bt_JAGS_bridge_formula_context, bridge_arguments(coded)),
            class = "BayesTools_formula_transform_unavailable")
          expect_identical(refusal$reason, "coding_mismatch", info = paste(input_info, coding))
          expect_identical(refusal$parameter, "mu", info = paste(input_info, coding))
          expect_match(conditionMessage(refusal), "codes random-effect block 'id' differently", fixed = TRUE,
            info = paste(input_info, coding))
        }
      }
    }
  }

  # a rebuilt block with other codes than the stored one is refused by the
  # bridge comparison
  saved <- .rc_legacy_state(.rc_legacy_draws(~ 1 + us(0 + g + g:x | id), list(intercept = normal), data,
    NULL, random))
  declared <- suppressMessages(JAGS_formula(~ 1 + us(0 + g + g:x | id), "mu", data, list(intercept = normal),
    prior_random = random), classes = "BayesTools_formula_reference_zero")$formula_design
  mismatches <- .bt_JAGS_bridge_formula_design_mismatches(list(mu = attr(saved, "formula_design")$mu),
    list(mu = declared))
  expect_true(length(mismatches) > 0L)
})

test_that("a fit saved by BayesTools 0.5.0 with an ignored random-effect multiplier replays", {

  data <- .rc_data()
  normal <- prior("normal", list(0, 1))
  formula <- ~ x + (1 | id)
  priors <- list(intercept = normal, x = normal)
  scaled_sd <- .rc_sd_prior()
  attr(scaled_sd, "multiply_by") <- "sigma"
  scaled <- prior_random(sd = scaled_sd)
  plain <- prior_random(sd = .rc_sd_prior())
  refused_class <- c("BayesTools_random_effects_multiply_by", "BayesTools_random_effects_error",
                     "simpleError", "error", "condition")

  # BayesTools 0.5.0 fitted the random intercept with the multiplier, ignored
  # it, and stored it with the SD prior; the draws carry that design
  saved <- .rc_legacy_state(.rc_legacy_draws(formula, priors, data, NULL, scaled))
  design <- attr(saved, "formula_design")$mu
  expect_identical(attr(design$prior_list$mu__xREx__id_intercept, "multiply_by"), "sigma")

  # the bridge formula context and JAGS_formula_draws() rebuild it from the
  # original inputs and from the inputs without the multiplier
  stored_context <- .bt_JAGS_bridge_formula_context(saved, NULL, NULL, NULL, NULL, NULL)
  raw <- saved
  attr(raw, "formula_design") <- NULL
  attr(raw, "prior_list") <- NULL
  for(input in list(scaled = scaled, plain = plain)){
    expect_identical(.bt_JAGS_bridge_formula_context(saved, list(mu = formula), list(mu = data),
                                                     list(mu = priors), NULL, list(mu = input)),
                     stored_context)
    redrawn <- JAGS_formula_draws(saved, formula, "mu", data, priors, prior_random = input)
    expect_identical(attr(redrawn, "formula_design")$mu$random_effects[[1L]]$model_matrix,
                     design$random_effects[[1L]]$model_matrix)
  }

  # the saved design records no applied multiplier, and its rebuilds apply none
  expect_false("sd_multiply_by" %in% names(design$random_effects[[1L]]))
  expect_false(.bt_formula_rebuild_state(formula, design, "test")$random_sd_multipliers)
  # a new compilation applies the multiplier, also for draws without a design
  # (test-JAGS-formula-random-multiplier.R)
  expect_match(JAGS_formula(formula, "mu", data, priors, prior_random = scaled)$formula_syntax,
               "mu__xREx__id_xRE_STDx[1] = sigma * mu__xREx__id_intercept", fixed = TRUE)
  expect_identical(attr(JAGS_formula_draws(raw, formula, "mu", data, priors, prior_random = scaled),
                        "formula_design")$mu$random_effects[[1L]]$sd_multiply_by, list("sigma"))
  # the multiplier of a slope SD, which 0.5.0 refused, stays refused in a rebuild
  legacy <- list(coding = "legacy", supplied = NULL, context = "test", parameter = "mu")
  expect_identical(class(tryCatch(.bt_JAGS_formula_compile(~ x + (1 + x | id), "mu", data, priors,
                                                           prior_random = scaled, rebuild = legacy),
                                  error = identity)), refused_class)
})

test_that("the cases of the declared-coding notice reproduce its sentences", {

  # the sentence of one record of the field 'cases'
  sentence <- function(case){
    random <- !is.na(case$block)
    holder <- if(random) "the block" else "the formula"
    text <- if(identical(case$omitted, "1")){
      paste0("'", case$term, "' is coded by treatment contrasts and ", holder,
        " has no intercept, so the reference level '", case$reference, "' ",
        if(random) "has no random effect" else "is fixed at zero")
    }else{
      several <- case$omitted_factor
      paste0("'", case$term, "' codes '", case$factor, "' by treatment contrasts and ", holder,
        " has no term '", case$omitted, "', so the '", case$omitted, "' coefficient", if(several) "s",
        " of the reference level '", case$reference, "' ",
        if(random){
          if(several) "have no random effect" else "has no random effect"
        }else{
          paste0(if(several) "are" else "is", " fixed at zero")
        })
    }
    if(random) paste0("in random-effect block '", case$block, "', ", text) else text
  }
  expect_cases <- function(notice, expected){
    expect_identical(notice$cases, expected)
    sentences <- vapply(seq_len(nrow(notice$cases)), function(i) sentence(notice$cases[i, ]), character(1))
    expect_true(startsWith(conditionMessage(notice),
      paste0("Formula for 'mu': ", paste0(sentences, collapse = "; "), ". Use ")))
  }
  records <- function(term, factor, reference, block, omitted, omitted_factor){
    data.frame(term = term, factor = factor, reference = reference, block = block, omitted = omitted,
      omitted_factor = omitted_factor, stringsAsFactors = FALSE)
  }
  data <- transform(.rc_data(), id2 = id)
  normal <- prior("normal", list(0, 1))
  treatment <- prior_factor("normal", list(0, 1), contrast = "treatment")

  # fixed effects: omitted continuous and factor terms, and an omitted intercept
  notice <- .rc_messages(JAGS_formula(~ g:h + g:x, "mu", data,
    list(intercept = normal, "g:h" = treatment, "g:x" = treatment)))
  expect_length(notice, 1L)
  expect_cases(notice[[1L]], records(
    term = c("g:h", "g:h", "g:x"), factor = c("g", "h", "g"), reference = c("a", "u", "a"),
    block = NA_character_, omitted = c("h", "g", "x"), omitted_factor = c(TRUE, TRUE, FALSE)))
  notice <- .rc_messages(JAGS_formula(~ 0 + g, "mu", data, list(g = treatment)))
  expect_length(notice, 1L)
  expect_cases(notice[[1L]], records("g", "g", "a", NA_character_, "1", FALSE))

  # a fixed-effect case with two random-coefficient blocks
  notice <- .rc_messages(JAGS_formula(~ 1 + g + g:x + diag(1 + g + g:x | id) + us(0 + h | id2),
    "mu", data, list(intercept = normal, g = treatment, "g:x" = treatment),
    prior_random = prior_random(id = random_block(sd = .rc_sd_prior()),
      id2 = random_block(sd = .rc_sd_prior()))))
  expect_length(notice, 1L)
  expect_cases(notice[[1L]], records(
    term = c("g:x", "g:x", "h"), factor = c("g", "g", "h"), reference = c("a", "a", "u"),
    block = c(NA, "id", "id2"), omitted = c("x", "x", "1"), omitted_factor = FALSE))
  # the pooled fields are those of the records
  expect_identical(notice[[1L]]$terms, unique(notice[[1L]]$cases$term[is.na(notice[[1L]]$cases$block)]))
  expect_identical(notice[[1L]]$blocks, unique(notice[[1L]]$cases$block[!is.na(notice[[1L]]$cases$block)]))
  expect_identical(notice[[1L]]$predictors, unique(notice[[1L]]$cases$factor))

  # an omitted character predictor is a factor: the records differ from those
  # of the numeric predictor only in 'omitted_factor', as the sentences do
  for(character_x in c(FALSE, TRUE)){
    block_data <- if(character_x) transform(data, x = rep(c("p", "q"), length.out = nrow(data))) else data
    notice <- .rc_messages(JAGS_formula(~ 1 + diag(1 + g:x | id), "mu", block_data, list(intercept = normal),
      prior_random = prior_random(id = random_block(sd = .rc_sd_prior(),
        contrasts = if(character_x) c(g = "treatment", x = "independent")))))
    expect_length(notice, 1L)
    expect_cases(notice[[1L]], records("g:x", "g", "a", "id", "x", character_x))
  }
})

test_that("block contrasts may name only some of the block's factors", {

  # a factor that 'contrasts' does not name is coded as without the argument:
  # by treatment contrasts when nothing else declares its contrast
  # (BayesTools 0.5.0 stopped with "subscript out of bounds")
  data <- .rc_data()
  for(formula in list(~ 1 + diag(1 + g:x + h | id), ~ 1 + diag(1 + g + h | id), ~ 1 + us(1 + g + h | id))){
    for(named in c("g", "h")){
      other <- setdiff(c("g", "h"), named)
      partial <- .rc_compile(formula, contrasts = stats::setNames("independent", named), data = data)
      explicit <- .rc_compile(formula, data = data,
        contrasts = stats::setNames(c("independent", "treatment"), c(named, other)))
      expect_identical(partial, explicit, info = paste(deparse(formula), named))
      expect_false(identical(partial, .rc_compile(formula, data = data)), info = paste(deparse(formula), named))
    }
  }

  # ... and by the contrast of its fixed-effect prior when it has one, in
  # either coding mode; naming it "treatment" would change its columns
  meandif <- prior_factor("mnormal", list(0, 1), contrast = "meandif")
  for(coding in c("declared", "R")){
    formula <- ~ 1 + h + diag(1 + g + h | id)
    attr(formula, "coding") <- coding
    compile <- function(contrasts){
      .rc_block(.rc_compile(formula, contrasts = contrasts, data = data,
        prior_list = list(intercept = prior("normal", list(0, 1)), h = meandif)))
    }
    inherited <- compile(NULL)$contrast_matrices[["h"]]
    expect_identical(compile(c(g = "independent"))$contrast_matrices[["h"]], inherited, info = coding)
    expect_false(identical(compile(c(g = "independent", h = "treatment"))$contrast_matrices[["h"]], inherited),
      info = coding)
  }

  # the remedy of the declared-coding notice names only the factors with a case
  normal <- prior("normal", list(0, 1))
  formula <- ~ 1 + diag(1 + g:x + h | id)
  notice <- .rc_messages(JAGS_formula(formula, "mu", data, list(intercept = normal), prior_random = .rc_random()))
  expect_length(notice, 1L)
  expect_identical(notice[[1L]]$cases$factor, "g")
  expect_true(grepl("random_block(contrasts = c(g = \"independent\")) for block 'id'",
    conditionMessage(notice[[1L]]), fixed = TRUE))
  remedied <- .rc_messages(JAGS_formula(formula, "mu", data, list(intercept = normal),
    prior_random = .rc_random(c(g = "independent"))))
  expect_length(remedied, 0L)
})
