skip_if_not_test_profile("unit")

# ============================================================================ #
# TEST FILE: Statements with more than two hypotheses
# ============================================================================ #
#
# "a vs b vs c" tests each hypothesis against the others with equal weights
# and, on request, lists the pairwise Bayes factors. The rows are built from
# ordinary two-sided statements, so the tests compare them with those
# statements and, where a closed form exists, with it.
#
# ============================================================================ #

.multiway_test_draws <- function(n = 200000L, seed = 1L){

  set.seed(seed)
  stats::rnorm(n, 0.30, 0.15)
}

.multiway_log_BF <- function(...){

  attr(hypothesis_BF(...), "raw_log_BF")
}


test_that("each hypothesis is tested against the others with equal weights", {

  posterior <- .multiway_test_draws()
  prior     <- prior("normal", list(0, 1))
  parts     <- c("mu < 0", "mu = 0", "mu > 0")
  statement <- paste(parts, collapse = " vs ")

  result <- hypothesis_BF(posterior, prior, statement, parameter = "mu",
                          density_method = "normal", seed = 1)
  expect_s3_class(result, "BayesTools_hypothesis_BF")
  expect_identical(result$Alternative, parts)
  expect_identical(result$Null, rep("others", 3L))
  expect_identical(names(result), c("Alternative", "Null", "BF", "BF_error"))
  expect_identical(rownames(result), c("mu (1.1)", "mu (1.2)", "mu (1.3)"))
  expect_null(attr(result, "pairwise"))

  # the value of a hypothesis is its Bayes factor against the unconstrained
  # distribution; a row divides it by the mean of the other values
  values <- exp(vapply(parts, function(part){
    .multiway_log_BF(posterior, prior, paste(part, "vs unconstrained"), parameter = "mu",
                     density_method = "normal", seed = 1)
  }, numeric(1)))
  expected <- vapply(seq_along(values), function(k) values[[k]] / mean(values[-k]), numeric(1))
  expect_lt(max(abs(attr(result, "raw_log_BF") - log(expected))), 1e-12)

  # against the closed form of a N(0.30, 0.15) posterior and a N(0, 1) prior
  # (200000 draws: the Monte Carlo error of the posterior mass below zero,
  # about 0.3%, and of the normal approximation of the ordinate)
  exact <- c(stats::pnorm(0, 0.30, 0.15) / 0.5, stats::dnorm(0, 0.30, 0.15) / stats::dnorm(0),
             stats::pnorm(0, 0.30, 0.15, lower.tail = FALSE) / 0.5)
  exact <- vapply(seq_along(exact), function(k) exact[[k]] / mean(exact[-k]), numeric(1))
  expect_lt(max(abs(attr(result, "raw_log_BF") - log(exact))), 0.03)

  # the display options add the hypothesis's own density or probability
  described <- hypothesis_BF(posterior, prior, statement, parameter = "mu",
                             density_method = "normal", seed = 1,
                             include_densities = TRUE, include_probabilities = TRUE,
                             include_method = TRUE)
  expect_identical(names(described), c(
    "Alternative", "Null", "BF", "BF_error", "prior_density", "posterior_density",
    "prior_prob_alt", "posterior_prob_alt", "method"
  ))
  expect_identical(is.na(described$prior_density), c(TRUE, FALSE, TRUE))
  expect_identical(is.na(described$prior_prob_alt), c(FALSE, TRUE, FALSE))
  expect_equal(described$prior_prob_alt[c(1L, 3L)], c(0.5, 0.5), tolerance = 1e-8)
  expect_equal(described$prior_density[[2L]], stats::dnorm(0), tolerance = 1e-8)

  # the orientation and scale of the displayed Bayes factor
  inverse <- hypothesis_BF(posterior, prior, statement, parameter = "mu",
                           density_method = "normal", seed = 1, logBF = TRUE, BF01 = TRUE)
  expect_equal(as.numeric(inverse$BF), -attr(result, "raw_log_BF"), tolerance = 1e-12)
  expect_identical(attr(inverse, "raw_log_BF"), attr(result, "raw_log_BF"))
})


test_that("regions of one quantity form a statement, with their Monte Carlo errors", {

  posterior <- .multiway_test_draws()
  prior     <- prior("normal", list(0, 1))
  result <- hypothesis_BF(posterior, prior, "mu < -0.1 vs -0.1 <= mu <= 0.1 vs mu > 0.1",
                          parameter = "mu", seed = 1, include_probabilities = TRUE)
  expect_identical(result$Alternative, c("mu < -0.1", "-0.1 <= mu <= 0.1", "mu > 0.1"))
  expect_identical(names(result), c("Alternative", "Null", "BF", "BF_error",
                                    "prior_prob_alt", "posterior_prob_alt"))
  mass <- function(lower, upper, mean, sd) stats::pnorm(upper, mean, sd) - stats::pnorm(lower, mean, sd)
  exact <- c(mass(-Inf, -0.1, 0.30, 0.15) / mass(-Inf, -0.1, 0, 1),
             mass(-0.1, 0.1, 0.30, 0.15) / mass(-0.1, 0.1, 0, 1),
             mass(0.1, Inf, 0.30, 0.15) / mass(0.1, Inf, 0, 1))
  exact <- vapply(seq_along(exact), function(k) exact[[k]] / mean(exact[-k]), numeric(1))
  # (the lower tail holds about 770 of the 200000 draws: 3.6% relative error)
  expect_lt(max(abs(attr(result, "raw_log_BF") - log(exact)) / c(4, 1, 1)), 0.03)
  expect_true(all(is.finite(result$BF_error)))
  expect_equal(sum(result$prior_prob_alt), 1, tolerance = 1e-8)
  expect_equal(sum(result$posterior_prob_alt), 1, tolerance = 1e-12)
})


test_that("the pairwise table lists every pair with the columns of a two-sided statement", {

  posterior <- .multiway_test_draws()
  prior     <- prior("normal", list(0, 1))
  parts     <- c("mu < 0", "mu = 0", "mu > 0")
  result <- hypothesis_BF(posterior, prior, paste(parts, collapse = " vs "), parameter = "mu",
                          density_method = "normal", seed = 1, include_pairwise = TRUE,
                          include_densities = TRUE, include_probabilities = TRUE)
  pairwise <- attr(result, "pairwise")
  expect_s3_class(pairwise, "BayesTools_hypothesis_BF")
  expect_identical(pairwise$Alternative, parts[c(1L, 1L, 2L)])
  expect_identical(pairwise$Null, parts[c(2L, 3L, 3L)])
  expect_identical(rownames(pairwise), c("mu (1.1-2)", "mu (1.1-3)", "mu (1.2-3)"))
  expect_identical(attr(result, "title"), "Hypotheses:")
  expect_identical(attr(pairwise, "title"), "Pairwise comparisons:")

  # a row is the two-sided statement of its pair
  pairs <- c("mu < 0 vs mu = 0", "mu < 0 vs mu > 0", "mu = 0 vs mu > 0")
  direct <- hypothesis_BF(posterior, prior, pairs, parameter = "mu", density_method = "normal",
                          seed = 1, include_densities = TRUE, include_probabilities = TRUE)
  expect_identical(attr(pairwise, "raw_log_BF"), attr(direct, "raw_log_BF"))
  expect_identical(names(pairwise), names(direct))
  for(column in setdiff(names(direct), c("Alternative", "Null", "BF"))){
    expect_identical(as.numeric(pairwise[[column]]), as.numeric(direct[[column]]), info = column)
  }
  # the null-side probabilities belong to the pairwise table only
  expect_false(any(c("prior_prob_null", "posterior_prob_null") %in% names(result)))
  expect_identical(is.na(pairwise$prior_prob_null), c(TRUE, FALSE, FALSE))

  # one long data frame holds both tables
  long <- as.data.frame(result)
  expect_identical(long$component, rep(c("hypothesis", "hypothesis/pairwise"), each = 3L))
  expect_identical(long$parameter, c(rownames(result), rownames(pairwise)))
  expect_identical(long$BF10, exp(c(attr(result, "raw_log_BF"), attr(pairwise, "raw_log_BF"))))
  expect_true(all(is.na(long$prior_prob_null[1:3])))

  # both tables are printed
  printed <- utils::capture.output(print(result))
  expect_true(all(c("Hypotheses:", "Pairwise comparisons:") %in% printed))

  # without a statement of more than two hypotheses the argument changes nothing
  two <- hypothesis_BF(posterior, prior, "mu > 0 vs mu = 0", parameter = "mu",
                       density_method = "normal", seed = 1)
  expect_identical(
    hypothesis_BF(posterior, prior, "mu > 0 vs mu = 0", parameter = "mu",
                  density_method = "normal", seed = 1, include_pairwise = TRUE),
    two
  )
})


test_that("ordinary statements and larger statements share a request", {

  posterior <- .multiway_test_draws()
  prior     <- prior("normal", list(0, 1))
  statements <- c("mu > 0", "mu < 0 vs mu = 0 vs mu > 0", "mu > 0.2 vs mu = 0.2")
  result <- hypothesis_BF(posterior, prior, statements, parameter = "mu", density_method = "normal",
                          seed = 1, include_probabilities = TRUE, include_pairwise = TRUE)
  expect_identical(rownames(result), c("mu (1)", "mu (2.1)", "mu (2.2)", "mu (2.3)", "mu (3)"))
  expect_identical(result$Null, c("mu <= 0", "others", "others", "others", "mu = 0.2"))
  # the ordinary rows are those of their own statements
  ordinary <- hypothesis_BF(posterior, prior, statements[c(1L, 3L)], parameter = "mu",
                            density_method = "normal", seed = 1, include_probabilities = TRUE)
  expect_identical(attr(result, "raw_log_BF")[c(1L, 5L)], attr(ordinary, "raw_log_BF"))
  expect_identical(result$prior_prob_null[c(1L, 5L)], ordinary$prior_prob_null)
  # the hypotheses of the larger statement have no null side to describe
  expect_true(all(is.na(result$prior_prob_null[2:4])))
  expect_identical(rownames(attr(result, "pairwise")), c("mu (2.1-2)", "mu (2.1-3)", "mu (2.2-3)"))
})


test_that("hypotheses that overlap or restrict different quantities are refused", {

  posterior <- .multiway_test_draws(n = 2000L)
  prior     <- prior("normal", list(0, 1))
  refused <- function(statement, pattern){
    error <- expect_error(
      hypothesis_BF(posterior, prior, statement, parameter = "mu"),
      class = "BayesTools_hypothesis_statement"
    )
    expect_match(conditionMessage(error), pattern, fixed = TRUE, info = statement)
  }
  refused("mu < 0.1 vs mu = 0 vs mu > 0", "'mu < 0.1' and 'mu > 0'")
  refused("mu < 0 vs -0.1 <= mu <= 0.1 vs mu > 0.1", "overlap")
  refused("mu = 0 vs mu = 0 vs mu > 0", "overlap")
  refused("mu < 0 vs 2 * mu = 0 vs mu > 0", "must restrict the same quantity")
  refused("mu < 0 vs mu != 0 vs mu > 0", "'mu != 0'")
  refused("mu < 0 vs unconstrained vs mu > 0", "'unconstrained'")
  # (a region of two expressions is no region of one quantity)
  refused("mu < -1 | 2 * mu > 3 vs mu = 0 vs 0 < mu <= 1", "is neither")

  # regions that meet at a bound, and a point at the bound of a region, exclude
  # each other up to a set without prior mass
  expect_s3_class(
    hypothesis_BF(posterior, prior, "mu <= 0 vs 0 <= mu <= 0.5 vs mu >= 0.5", parameter = "mu"),
    "BayesTools_hypothesis_BF"
  )
  expect_s3_class(
    hypothesis_BF(posterior, prior, "mu < 0 vs mu = 0 vs mu >= 0", parameter = "mu",
                  density_method = "normal"),
    "BayesTools_hypothesis_BF"
  )
  # a disjunction of comparisons of the quantity is a region of it
  expect_s3_class(
    hypothesis_BF(posterior, prior, "mu < 0 | mu > 1 vs 0 <= mu <= 0.5 vs 0.5 < mu <= 1",
                  parameter = "mu"),
    "BayesTools_hypothesis_BF"
  )
})


test_that("fitted models and marginal means take statements with more than two hypotheses", {

  fit <- .hypothesis_conditional_test_fit()
  parts <- c("f[A] < f[B]", "f[A] = f[B]", "f[A] > f[B]")
  statement <- paste(parts, collapse = " vs ")

  result <- hypothesis_BF(fit, statement, seed = 1, include_pairwise = TRUE)
  expect_identical(result$Alternative, parts)
  expect_identical(result$Null, rep("others", 3L))
  values <- exp(vapply(parts, function(part){
    .multiway_log_BF(fit, paste(part, "vs unconstrained"), seed = 1)
  }, numeric(1)))
  expected <- vapply(seq_along(values), function(k) values[[k]] / mean(values[-k]), numeric(1))
  expect_lt(max(abs(attr(result, "raw_log_BF") - log(expected))), 1e-12)
  pairs <- c("f[A] < f[B] vs f[A] = f[B]", "f[A] < f[B] vs f[A] > f[B]", "f[A] = f[B] vs f[A] > f[B]")
  expect_identical(attr(attr(result, "pairwise"), "raw_log_BF"), .multiway_log_BF(fit, pairs, seed = 1))
  # the statement is conditional on the inclusion of the factor, as its parts
  expect_match(attr(result, "footnotes"), "^f: conditional on its inclusion")
  # on the model-averaged posterior the point is a prior point mass
  expect_error(hypothesis_BF(fit, statement, conditional = FALSE))

  # a second statement of the call keeps its own row
  both <- hypothesis_BF(fit, c(statement, "intercept > 0"), seed = 1)
  expect_identical(both$Null, c(rep("others", 3L), "intercept <= 0"))
  expect_identical(attr(both, "raw_log_BF")[1:3], attr(result, "raw_log_BF"))

  # marginal means: the same statement on the difference of two levels
  emm <- .hypothesis_conditional_marginal_model(fit, "bt_hypothesis_multiway_emm")
  marginal <- hypothesis_BF_model(emm$model, statement, seed = 1, include_pairwise = TRUE)
  expect_lt(max(abs(attr(marginal, "raw_log_BF") - attr(result, "raw_log_BF"))), 1e-8)
  expect_lt(max(abs(attr(attr(marginal, "pairwise"), "raw_log_BF") -
                      attr(attr(result, "pairwise"), "raw_log_BF"))), 1e-8)
  # and on one level, a point between two regions
  level <- hypothesis_BF_model(emm$model, "f[A] < 0 vs f[A] = 0 vs f[A] > 0", seed = 1)
  expect_identical(level$Alternative, c("f[A] < 0", "f[A] = 0", "f[A] > 0"))
  expect_true(all(is.finite(attr(level, "raw_log_BF"))))
})


test_that("hypothesis_parse() reads a statement with more than two hypotheses as hypothesis_BF() evaluates it", {

  # on a prior: the two-sided statements of the request, the structure that
  # hypothesis_BF() attaches to its table
  posterior <- .multiway_test_draws(n = 2000L)
  prior     <- prior("normal", list(0, 1))
  request   <- c("mu > 0.2", "mu < 0 vs mu = 0 vs mu > 0")
  parsed    <- hypothesis_parse(request)
  expect_s3_class(parsed, "BayesTools_hypothesis_ast")
  expect_identical(
    vapply(parsed$statements, `[[`, character(1), "source"),
    c("mu > 0.2", "mu < 0 vs unconstrained", "mu = 0 vs unconstrained", "mu > 0 vs unconstrained")
  )
  result <- hypothesis_BF(posterior, prior, request, parameter = "mu", density_method = "normal", seed = 1)
  expect_identical(attr(result, "hypothesis_ast"), parsed)
  expect_identical(hypothesis_symbols(parsed), "mu")
  # a statement that hypothesis_BF() refuses is refused alike
  expect_error(hypothesis_parse("mu < 0.1 vs mu = 0 vs mu > 0"), "overlap",
               class = "BayesTools_hypothesis_statement")

  # on a model parameter: read with the catalog of the fit, the hypotheses
  # resolve to their targets before anything is evaluated
  fit       <- .hypothesis_conditional_test_fit()
  catalog   <- parameter_catalog(fit)
  statement <- "intercept < 0.1 vs intercept = 0.1 vs intercept > 0.1"
  parsed    <- hypothesis_parse(statement, catalog = catalog, simplify_names = TRUE)
  expect_length(parsed$statements, 3L)
  expect_identical(hypothesis_render(parsed),
                   hypothesis_render(attr(hypothesis_BF(fit, statement, seed = 1), "hypothesis_ast")))
  expect_identical(unique(hypothesis_resolve(parsed, catalog)$occurrences$canonical_name), "mu_intercept")

  # statements with one or two hypotheses are parsed as before
  for(statement in c("mu > 0 vs mu = 0", "mu = 0", "`a vs b` = 0 vs theta != 0")){
    expect_identical(
      hypothesis_parse(statement),
      structure(list(schema_version = 1L, statements = list(
        BayesTools:::.bt_hypothesis_ast_statement_from_spec(
          BayesTools:::.hypothesis_parse_statement_spec(statement, statement, statement)
        )
      )), class = c("BayesTools_hypothesis_ast", "list")),
      info = statement
    )
  }
  # an empty hypothesis keeps the parser's refusal
  expect_error(hypothesis_parse("theta > 0 vs  vs theta < 0"),
               "Hypothesis must contain one statement or one explicit 'vs' comparison.", fixed = TRUE)
})


test_that("a catalog alias that contains 'vs' separates no hypotheses", {

  # the alias 'a vs b vs c' of the intercept, in the catalog and in the
  # metadata of a provider of the fit
  fit     <- .hypothesis_conditional_test_fit()
  catalog <- parameter_catalog(fit)
  alias   <- catalog$aliases[catalog$aliases$alias == "(mu) intercept", , drop = FALSE][1L, , drop = FALSE]
  alias$alias       <- "a vs b vs c"
  alias$label_parts <- I(list(NULL))
  catalog  <- parameter_catalog_extend(catalog, catalog$quantities[FALSE, , drop = FALSE], alias, "test")
  provider <- hypothesis_provider(fit)
  metadata <- provider$metadata()
  metadata$catalog  <- catalog
  provider$metadata <- function() metadata
  registerS3method("hypothesis_provider", "bt_hypothesis_alias_vs", function(object, ...) provider,
                   envir = asNamespace("BayesTools"))
  model <- structure(list(), class = "bt_hypothesis_alias_vs")

  # one, two, and three hypotheses, read as with the alias in backticks
  quoted <- c("`a vs b vs c` > 0.1", "`a vs b vs c` > 0.1 vs `a vs b vs c` < 0",
              "`a vs b vs c` < 0.1 vs `a vs b vs c` = 0.1 vs `a vs b vs c` > 0.1")
  for(i in seq_along(quoted)){
    statement <- gsub("`", "", quoted[[i]], fixed = TRUE)
    parsed    <- hypothesis_parse(statement, catalog = catalog)
    expect_length(parsed$statements, c(1L, 1L, 3L)[[i]])
    expect_identical(hypothesis_render(parsed), hypothesis_render(hypothesis_parse(quoted[[i]], catalog = catalog)),
                     info = statement)
    expect_identical(unique(hypothesis_resolve(parsed, catalog)$occurrences$canonical_name), "mu_intercept",
                     info = statement)
  }
  # the fitted-model entry point reads them alike
  statement <- "a vs b vs c < 0.1 vs a vs b vs c = 0.1 vs a vs b vs c > 0.1"
  result    <- hypothesis_BF_model(model, statement, seed = 1)
  expect_identical(result$Alternative, c("a vs b vs c < 0.1", "a vs b vs c = 0.1", "a vs b vs c > 0.1"))
  expect_identical(attr(result, "raw_log_BF"),
                   attr(hypothesis_BF(fit, "intercept < 0.1 vs intercept = 0.1 vs intercept > 0.1", seed = 1),
                        "raw_log_BF"))
  expect_identical(attr(hypothesis_BF_model(model, "a vs b vs c > 0.1", seed = 1), "raw_log_BF"),
                   attr(hypothesis_BF(fit, "intercept > 0.1", seed = 1), "raw_log_BF"))
})

test_that("a statement is split as written when its parts are hypotheses, and with the catalog aliases otherwise", {

  # a catalog alias of the intercept, in the catalog and in the metadata of a
  # provider of the fit
  fit      <- .hypothesis_conditional_test_fit()
  catalog  <- parameter_catalog(fit)
  provider <- hypothesis_provider(fit)
  aliased  <- function(name){
    alias <- catalog$aliases[catalog$aliases$alias == "(mu) intercept", , drop = FALSE][1L, , drop = FALSE]
    alias$alias       <- name
    alias$label_parts <- I(list(NULL))
    extended <- parameter_catalog_extend(catalog, catalog$quantities[FALSE, , drop = FALSE], alias, "test")
    metadata <- provider$metadata()
    metadata$catalog <- extended
    model_provider <- provider
    model_provider$metadata <- function() metadata
    registerS3method("hypothesis_provider", "bt_hypothesis_alias_split", function(object, ...) model_provider,
                     envir = asNamespace("BayesTools"))
    list(catalog = extended, model = structure(list(), class = "bt_hypothesis_alias_split"))
  }
  ordinary <- "intercept < 0 vs intercept = 0 vs intercept > 0"
  expected <- attr(hypothesis_BF(fit, ordinary, seed = 1), "raw_log_BF")

  # an alias that spans the separators of a statement whose parts are
  # hypotheses: the statement as written, and the alias in backticks
  name  <- "intercept < 0 vs intercept = 0 vs intercept"
  setup <- aliased(name)
  expect_length(hypothesis_parse(ordinary, catalog = setup$catalog)$statements, 3L)
  expect_identical(attr(hypothesis_BF_model(setup$model, ordinary, seed = 1), "raw_log_BF"), expected)
  quoted <- paste0("`", name, "` > 0")
  parsed <- hypothesis_parse(quoted, catalog = setup$catalog)
  expect_length(parsed$statements, 1L)
  expect_identical(unique(hypothesis_resolve(parsed, setup$catalog)$occurrences$canonical_name), "mu_intercept")
  expect_identical(attr(hypothesis_BF_model(setup$model, quoted, seed = 1), "raw_log_BF"),
                   attr(hypothesis_BF(fit, "intercept > 0", seed = 1), "raw_log_BF"))

  # a reading whose parts the parser reads but the expansion refuses (a
  # negated point) is not taken: the statement is one region on the alias
  name      <- "intercept != 0 vs intercept = 0 vs intercept"
  setup     <- aliased(name)
  statement <- paste(name, "> 0")
  quoted    <- paste0("`", name, "` > 0")
  parsed    <- hypothesis_parse(statement, catalog = setup$catalog)
  expect_length(parsed$statements, 1L)
  expect_identical(hypothesis_render(parsed), hypothesis_render(hypothesis_parse(quoted, catalog = setup$catalog)))
  for(written in c(statement, quoted)){
    expect_identical(attr(hypothesis_BF_model(setup$model, written, seed = 1), "raw_log_BF"),
                     attr(hypothesis_BF(fit, "intercept > 0", seed = 1), "raw_log_BF"), info = written)
  }

  # an alias whose quote or parenthesis hides the separators of the statement
  # as written, or whose operator makes a part of it a negated point or no
  # hypothesis: read with the aliases as names (an operator inside an alias
  # is no operator), unquoted as in backticks
  for(name in c("owner's vs term", "owner( vs term", "owner != term vs name", "owner title != term vs name")){
    setup     <- aliased(name)
    quoted    <- paste0("`", name, "` ", c("< 0", "= 0", "> 0"), collapse = " vs ")
    statement <- gsub("`", "", quoted, fixed = TRUE)
    parsed    <- hypothesis_parse(statement, catalog = setup$catalog)
    expect_length(parsed$statements, 3L)
    expect_identical(hypothesis_render(parsed), hypothesis_render(hypothesis_parse(quoted, catalog = setup$catalog)),
                     info = name)
    for(written in c(statement, quoted)){
      expect_identical(attr(hypothesis_BF_model(setup$model, written, seed = 1), "raw_log_BF"), expected, info = written)
    }
  }
})

test_that("the generated statements read a catalog alias within each hypothesis, never across their separator", {

  # an alias of the intercept that spans the separator of a generated pair
  # ('intercept = 0 vs intercept > 0') or of a generated 'h vs unconstrained'
  fit      <- .hypothesis_conditional_test_fit()
  catalog  <- parameter_catalog(fit)
  provider <- hypothesis_provider(fit)
  aliased  <- function(name){
    alias <- catalog$aliases[catalog$aliases$alias == "(mu) intercept", , drop = FALSE][1L, , drop = FALSE]
    alias$alias       <- name
    alias$label_parts <- I(list(NULL))
    extended <- parameter_catalog_extend(catalog, catalog$quantities[FALSE, , drop = FALSE], alias, "test")
    metadata <- provider$metadata()
    metadata$catalog <- extended
    model_provider <- provider
    model_provider$metadata <- function() metadata
    registerS3method("hypothesis_provider", "bt_hypothesis_alias_pairs", function(object, ...) model_provider,
                     envir = asNamespace("BayesTools"))
    list(catalog = extended, model = structure(list(), class = "bt_hypothesis_alias_pairs"))
  }
  parts     <- c("intercept < 0", "intercept = 0", "intercept > 0")
  statement <- paste(parts, collapse = " vs ")
  plain     <- hypothesis_BF(fit, statement, include_pairwise = TRUE, seed = 1)
  pairs     <- utils::combn(3L, 2L)
  # each pair as an ordinary two-sided statement on the catalog without the alias
  ordinary  <- vapply(seq_len(ncol(pairs)), function(k){
    attr(hypothesis_BF(fit, paste(parts[pairs[1L, k]], "vs", parts[pairs[2L, k]]), seed = 1), "raw_log_BF")
  }, numeric(1))
  expect_identical(attr(attr(plain, "pairwise"), "raw_log_BF"), ordinary)

  for(name in c("intercept = 0 vs intercept", "0 vs unconstrained")){
    setup  <- aliased(name)
    result <- hypothesis_BF_model(setup$model, statement, include_pairwise = TRUE, seed = 1)
    expect_identical(attr(result, "raw_log_BF"), attr(plain, "raw_log_BF"), info = name)
    expect_identical(result$Alternative, parts, info = name)
    pairwise <- attr(result, "pairwise")
    expect_identical(attr(pairwise, "raw_log_BF"), ordinary, info = name)
    expect_identical(pairwise$Alternative, parts[pairs[1L, ]], info = name)
    expect_identical(pairwise$Null, parts[pairs[2L, ]], info = name)
    expect_identical(rownames(pairwise), rownames(attr(plain, "pairwise")), info = name)
    # the parsed tree of the statement reads the hypotheses alike
    expect_identical(hypothesis_render(hypothesis_parse(statement, catalog = setup$catalog)),
                     hypothesis_render(hypothesis_parse(statement, catalog = catalog)), info = name)
  }
})
