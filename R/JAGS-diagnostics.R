#' @title Plot diagnostics of a 'JAGS' model
#'
#' @description Creates density plots, trace plots, and autocorrelation plots
#' for a given parameter of a JAGS model.
#'
#' @param fit a JAGS model fitted via [JAGS_fit()] or a derived-draw view from
#' [JAGS_with_draws()]. Diagnostics describe the supplied view draws.
#' @param parameter parameter to be plotted
#' @param type what type of model diagnostic should be plotted. The available
#' options are \code{"density"}, \code{"trace"}, and \code{"autocorrelation"}
#' @param plot_type whether to use a base plot \code{"base"}
#' or ggplot2 \code{"ggplot"} for plotting.
#' @param xlim x plotting range
#' @param ylim y plotting range
#' @param lags number of lags to be shown for the autocorrelation plot.
#' Defaults to \code{30}.
#' @param statistic trace quantity. \code{"value"} shows parameter draws.
#' \code{"inclusion"} shows the fraction of each batch in the declared
#' alternative group and needs every component declared null or alternative,
#' with both present.
#' \code{"component"} shows the fraction in each individual
#' mixture component, on separate plots, including unvisited components. A
#' binary null/alternative decision shows the alternative alone.
#' \code{"switching"} shows the fraction of adjacent retained draws in the
#' same batch that changed component, including switches within a group.
#' The last three statistics need a trace plot without \code{transformations}
#' and a monitored indicator. These include a mixture or spike-and-slab prior
#' with at least two components (also as an ordered total), a random-effect
#' allocation gate, and the realized inclusion of a gated R-squared budget
#' term or total. A budget spike closes every term in that draw.
#' @param batch_size optional number of retained draws per batch for an indicator
#' trace. An explicit width keeps the final partial batch. By default the
#' shortest chain is divided into approximately the square root of its length
#' in balanced batches; longer chains use the same approximate width.
#' Switching needs at least two draws per batch and chain.
#' @details Indicator traces place each batch at its mean iteration index
#' and keep chains separate. A final switching batch with one draw has no rate
#' and is not drawn. The components of a publication-bias mixture are traced
#' with \code{parameter = "bias"}. An unavailable indicator diagnostic raises a
#' \code{BayesTools_plot_condition}.
#' @details The trace shows the iteration index of every retained draw on its
#' x axis (thinned chains keep their positions), as [JAGS_draw_geometry()]
#' numbers them: BayesTools iteration indices, which count the requested
#' adaptation also when JAGS runs no adaptation iterations and therefore can
#' differ from the iteration counter of JAGS.
#' Autocorrelation uses the retained iteration positions.
#' Requested lags without finite observation pairs, beyond the retained chain,
#' or with nonfinite autocorrelation are retained as \code{NA}. One warning per
#' parameter and chain has classes \code{BayesTools_autocorrelation_unavailable}
#' and \code{BayesTools_plot_condition}, with \code{parameter}, \code{chain},
#' \code{unavailable_lags}, \code{pair_count} and \code{reason} fields.
#' Computed x/y objects retain full-length \code{pair_count} and
#' \code{unavailability_reason} attributes; both renderers display finite bars
#' only. No iteration compression, replacement estimate or confidence band is
#' introduced.
#'
#' Coordinates whose convergence role is \code{"structural"} (see
#' [JAGS_check_convergence()]) are constants of the prior: the weight bins that
#' the prior fixes (for example by [wf_fixed()]) or the coefficients of an
#' ordered prior with a point total and fixed allocation. The density and
#' autocorrelation diagnostics omit them when their draws are constant, and
#' when nothing else remains the call returns \code{NULL} with a message, as for
#' a spike prior; the trace is produced as for any other parameter. A parameter
#' with a [prior_none()] prior is not sampled: the call returns \code{NULL} with
#' a message for every type of \code{statistic = "value"}.
#' @param as_data if true, return the computed panels and style without drawing.
#' @param data panels prepared with \code{as_data = TRUE}.
#' @param ... named graphical arguments. For prepared plots, use \code{col},
#' \code{lwd}, \code{lty}, \code{main}, \code{xlab}, \code{ylab}, or the
#' \code{cex.} and \code{col.} options for axis, lab and main.
#' @inheritParams density.prior
#' @inheritParams plot.prior
#' @inheritParams print.prior
#' @inheritParams BayesTools_model_tables
#'
#' @seealso [JAGS_fit()] [JAGS_check_convergence()]
#'
#' @return With \code{as_data = TRUE}, a list of panels, one per coordinate,
#' with separate chains and their plotting ranges. A fixed parameter gives an
#' empty list of panels. Save the result with \code{saveRDS()} and render it
#' with \code{bt_draw_diagnostic()} without the fitted model.
#' Drawing returns either \code{NULL} if \code{plot_type = "base"}
#' or an object/list of objects (depending on the number of parameters to be plotted)
#' of class 'ggplot' if \code{plot_type = "ggplot"}.
#'
#' @name JAGS_diagnostics
#' @aliases JAGS_diagnostics_density JAGS_diagnostics_autocorrelation JAGS_diagnostics_trace
#' @export JAGS_diagnostics
#' @export JAGS_diagnostics_density
#' @export JAGS_diagnostics_autocorrelation
#' @export JAGS_diagnostics_trace

#' @rdname JAGS_diagnostics
JAGS_diagnostics                 <- function(fit, parameter, type, plot_type = "base",
                                             xlim = NULL, ylim = NULL, lags = 30, n_points = 1000,
                                             transformations = NULL, transform_factors = FALSE,
                                             short_name = FALSE, parameter_names = FALSE, formula_prefix = TRUE, ...,
                                             statistic = "value", batch_size = NULL, as_data = FALSE){

  check_bool(as_data, "as_data", allow_NA = FALSE)

  if("transform_orthonormal" %in% ...names()){
    stop("The 'transform_orthonormal' argument was removed; use 'transform_factors = TRUE'.",
         call. = FALSE)
  }

  # check fits
  if(!inherits(fit, "BayesTools_fit"))
    stop("'fit' must be a 'BayesTools_fit' object.", call. = FALSE)

  check_char(type, "type", allow_values = c("density", "trace", "autocorrelation"))
  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  check_char(statistic, "statistic", allow_values = c("value", "inclusion", "component", "switching"), allow_NA = FALSE)
  indicator_trace <- statistic != "value"
  if(indicator_trace && type != "trace"){
    .bt_diagnostics_unavailable("Indicator statistics require 'type = \"trace\"'.")
  }
  if(!is.null(batch_size) && !indicator_trace){
    .bt_diagnostics_unavailable("'batch_size' applies only to an indicator trace.")
  }
  if(indicator_trace && !is.null(transformations)){
    .bt_diagnostics_unavailable("'transformations' apply only to 'statistic = \"value\"'.")
  }
  # an indicator has no factor coordinates; the flag is still validated
  if(indicator_trace) check_bool(transform_factors, "transform_factors")
  if(!is.null(batch_size)){
    check_int(batch_size, "batch_size", lower = if(statistic == "switching") 2 else 1, allow_NA = FALSE)
  }
  if(type == "autocorrelation"){
    check_int(
      lags,
      "lags",
      lower = 0,
      allow_NA = FALSE
    )
  }
  prior_list <- attr(fit, "prior_list")
  check_list(prior_list, "prior_list")
  if(!all(sapply(prior_list, is.prior)))
    stop("'prior_list' must be a list of priors.")
  check_char(parameter, "parameter", allow_values = c(names(prior_list), if(any(names(prior_list) == "bias")) c("PET", "PEESE", "omega", "alpha", "pi_null")))
  if(indicator_trace && is.null(prior_list[[parameter]])){
    .bt_diagnostics_unavailable("Indicator statistics for '", parameter, "' use the publication-bias mixture; ",
                                "use 'parameter = \"bias\"'.")
  }
  if(!is.null(transformations))
    check_char(names(transformations), "names(transformations)", allow_values = parameter)
  if(parameter == "omega" && !is.null(prior_list[["bias"]]) && !.selection_prior_has_selection(prior_list[["bias"]]))
    stop("'omega' diagnostics require at least one weightfunction component in the 'bias' prior.", call. = FALSE)
  if(parameter %in% c("PET", "PEESE") && is.null(prior_list[[parameter]]) && !is.null(prior_list[["bias"]])){
    bias_components <- if(is.prior.mixture(prior_list[["bias"]])) unclass(prior_list[["bias"]]) else list(prior_list[["bias"]])
    has_branch <- if(parameter == "PET") is.prior.PET else is.prior.PEESE
    if(!any(vapply(bias_components, has_branch, logical(1))))
      stop("'", parameter, "' diagnostics require at least one ", parameter, " component in the 'bias' prior.", call. = FALSE)
  }
  if(parameter %in% c("alpha", "pi_null") && !is.null(prior_list[["bias"]]) && !.selection_prior_has_phacking(prior_list[["bias"]]))
    stop("'alpha' and 'pi_null' diagnostics require at least one p-hacking component in the 'bias' prior.", call. = FALSE)
  .bt_require_fit_contract(fit)

  # Keep the no-plot result explicit in detached data.
  prepared <- function(panels = list(), style = list()) {
    data <- list(version = 1L, parameter = parameter, type = type, statistic = statistic,
                 batch_size = batch_size, lags = if (type == "autocorrelation") lags,
                 panels = panels, style = style)
    .bt_check_diagnostic_data(data)
    data
  }

  # do not produce diagnostics for a spike prior
  if(!indicator_trace && is.prior.point(prior_list[[parameter]])){
    message("No diagnostic plots are produced for a spike prior distribution")
    return(if (as_data) prepared() else NULL)
  }

  # a parameter without a prior is not sampled: there are no draws to diagnose
  if(!indicator_trace && is.prior.none(prior_list[[parameter]])){
    message("No diagnostic plots are produced for a parameter without a prior distribution (prior_none())")
    return(if (as_data) prepared() else NULL)
  }

  # prepare the plot data
  if(indicator_trace){
    plot_data <- .diagnostics_indicator_data(fit, parameter, prior_list[[parameter]], statistic, batch_size)
    if(is.null(ylim)) ylim <- c(0, 1)
  }else{
    plot_data <- .diagnostics_plot_data(fit = fit, parameter = parameter, prior_list = prior_list, transformations = transformations, transform_factors = transform_factors)
  }

  # columns declared constant by the prior (fixed weightfunction bins) have no
  # density or autocorrelation: with nothing else to show, behave as for a spike
  structural <- attr(plot_data, "structural", exact = TRUE)
  if(type != "trace" && length(structural) > 0L && all(structural)){
    message("No diagnostic plots are produced for a spike prior distribution")
    return(if (as_data) prepared() else NULL)
  }

  plot_data <- switch(
    type,
    "density"         = .diagnostics_plot_data_density(plot_data, n_points, xlim),
    "trace"           = .diagnostics_plot_data_trace(plot_data, n_points, ylim),
    "autocorrelation" = .diagnostics_plot_data_autocorrelation(plot_data, n_points, lags)
  )


  # prepare nice parameter names
  display_prior <- if(parameter %in% c("PET", "PEESE", "omega", "alpha", "pi_null") && !is.null(prior_list[["bias"]])){
    prior_list[["bias"]]
  }else{
    prior_list[[parameter]]
  }
  parameter_name <- .bt_label(
    attr(plot_data, "label_parts", exact = TRUE),
    style          = "table",
    formula_prefix = formula_prefix
  )

  # get default plot settings
  dots      <- list(...)
  main      <- if(indicator_trace){
    if(statistic == "component") paste0(parameter_name, " (", names(plot_data), ")") else parameter_name
  }else if(parameter %in% c("alpha", "pi_null")){
    parameter
  }else{
    print(display_prior, plot = TRUE, short_name = short_name, parameter_names = parameter_names)
  }
  xlab      <- switch(
    type,
    "density"         = parameter_name,
    "trace"           = "Iteration",
    "autocorrelation" = "Lag"
  )
  ylab      <- switch(
    type,
    "density"         = "Density",
    "trace"           = parameter_name,
    "autocorrelation" = paste0("Autocorrelation(", parameter_name, ")")
  )
  if(indicator_trace){
    ylab <- switch(statistic, inclusion = "Inclusion probability",
                   component = "Component probability", switching = "Fraction switching")
  }


  if(is.null(dots[["main"]])) dots$main <-  main
  if(is.null(dots[["xlab"]])) dots$xlab <-  xlab
  if(is.null(dots[["ylab"]])) dots$ylab <-  ylab

  if(is.null(dots[["col"]]))  dots$col  <-  "black"
  if(is.null(dots[["lty"]]))  dots$lty  <-  1
  if(is.null(dots[["lwd"]]))  dots$lwd  <-  1

  panels <- .bt_diagnostic_panels(plot_data, type)
  if (as_data) {
    dots$main <- .bt_diagnostic_title_parts(dots$main)
    return(prepared(panels, dots))
  }
  .bt_render_diagnostic(panels, dots, type, indicator_trace, plot_type)
}

# Preserve plotmath prior titles in plain values. Only the operators used by
# print.prior() can be reconstructed. Neither text nor calls are evaluated.
.bt_diagnostic_title_parts <- function(x) {
  if (is.symbol(x)) return(list(symbol = as.character(x)))
  if (!is.call(x)) return(x)
  list(op = as.character(x[[1L]]), args = lapply(as.list(x)[-1L], .bt_diagnostic_title_parts))
}

.bt_diagnostic_title <- function(x) {
  if (is.character(x) || is.numeric(x)) return(x)
  if (is.list(x) && identical(names(x), "symbol") &&
      is.character(x$symbol) && length(x$symbol) == 1L && !is.na(x$symbol)) {
    # bquote() uses the empty symbol for omitted parts.
    return(if (nzchar(x$symbol)) as.name(x$symbol) else bquote())
  }
  if (!is.list(x) || !identical(names(x), c("op", "args")) ||
      !is.character(x$op) || length(x$op) != 1L ||
      !x$op %in% c("~", "+", "-", "*", "(", "[", "italic") ||
      !is.list(x$args) || !length(x$args) || length(x$args) > 2L) {
    .bt_diagnostics_unavailable("Invalid diagnostic title.")
  }
  as.call(c(list(as.name(x$op)), lapply(x$args, .bt_diagnostic_title)))
}

.bt_diagnostic_styles <- c("main", "xlab", "ylab", "col", "lty", "lwd",
                           "cex.axis", "cex.lab", "cex.main", "col.axis", "col.lab", "col.main")

.bt_diagnostic_panels <- function(plot_data, type) {
  lapply(plot_data, function(panel) {
    chains <- lapply(panel, function(chain) {
      values <- list(x = chain$x, y = chain$y)
      if (type == "autocorrelation") {
        values$pair_count <- attr(chain, "pair_count", exact = TRUE)
        values$reason <- attr(chain, "unavailability_reason", exact = TRUE)
      }
      values
    })
    list(x_range = attr(panel, "x_range", exact = TRUE),
         y_range = attr(panel, "y_range", exact = TRUE), chains = chains)
  })
}

.bt_check_diagnostic_data <- function(data) {
  fail <- function() .bt_diagnostics_unavailable("Invalid stored diagnostic. Prepare the plot again.")
  number <- function(x) is.numeric(x) && is.null(dim(x))
  choice <- function(x, choices) is.character(x) && length(x) == 1L && x %in% choices
  limits <- function(x) number(x) && length(x) == 2L && all(is.finite(x))
  if (!is.list(data) ||
      !identical(names(data), c("version", "parameter", "type", "statistic", "batch_size",
                               "lags", "panels", "style")) ||
      !identical(data$version, 1L) || !is.character(data$parameter) ||
      length(data$parameter) != 1L || is.na(data$parameter) || !nzchar(data$parameter) ||
      !choice(data$type, c("trace", "density", "autocorrelation")) ||
      !choice(data$statistic, c("value", "inclusion", "component", "switching")) ||
      !is.list(data$panels) || !is.list(data$style)) fail()
  indicator <- data$statistic != "value"
  acf <- data$type == "autocorrelation"
  integer_at_least <- function(x, low) {
    number(x) && length(x) == 1L && is.finite(x) && x >= low && x == floor(x)
  }
  if ((indicator && data$type != "trace") ||
      (!is.null(data$batch_size) && (!indicator ||
       !integer_at_least(data$batch_size, if (data$statistic == "switching") 2L else 1L))) ||
      (acf && !integer_at_least(data$lags, 0L)) || (!acf && !is.null(data$lags))) fail()
  panels <- data$panels
  if (!length(panels)) {
    if (indicator || length(data$style)) fail()
    return(invisible(NULL))
  }
  style <- data$style
  if (is.null(names(panels)) || anyNA(names(panels)) || any(!nzchar(names(panels))) ||
      anyDuplicated(names(panels)) || anyDuplicated(names(style)) ||
      !all(.bt_diagnostic_styles[1:6] %in% names(style)) ||
      any(!names(style) %in% .bt_diagnostic_styles)) fail()
  if (!is.list(panels[[1L]])) fail()
  n_chains <- length(panels[[1L]][["chains"]])
  if (!n_chains) fail()
  title <- .bt_diagnostic_title(style$main)
  if (indicator && !length(title) %in% c(1L, length(panels))) {
    .bt_diagnostics_unavailable("'main' must have length 1 or one title for each of the ",
                                length(panels), " indicator trace plots.")
  }
  for (key in setdiff(names(style), "main")) {
    value <- style[[key]]
    if (!is.null(value) && (!is.atomic(value) || is.object(value) || !is.null(dim(value)))) fail()
    if (key %in% c("col", "lwd", "lty") && length(value) != 1L && length(value) < n_chains) {
      .bt_diagnostics_unavailable("Supply one '", key, "' or one per chain.")
    }
  }
  for (panel in panels) {
    if (!is.list(panel) || !identical(names(panel), c("x_range", "y_range", "chains")) ||
        !limits(panel$x_range) || !limits(panel$y_range) ||
        !is.list(panel$chains) || length(panel$chains) != n_chains) fail()
    for (chain in panel$chains) {
      if (!is.list(chain) || !identical(names(chain), c("x", "y", if (acf) c("pair_count", "reason"))) ||
          !number(chain$x) || !number(chain$y) || !length(chain$x) ||
          length(chain$x) != length(chain$y) || any(!is.finite(chain$x)) ||
          any(is.infinite(chain$y)) || any(is.nan(chain$y))) fail()
      x <- chain$x
      y <- chain$y
      if (data$type == "density" && (anyNA(y) || any(y < 0))) fail()
      if (data$type == "trace" && is.unsorted(x, strictly = TRUE)) fail()
      if (indicator && (any(y < 0 | y > 1, na.rm = TRUE) ||
          (anyNA(y) && (data$statistic != "switching" || length(y) == 1L || anyNA(y[-length(y)]))))) fail()
      if (acf && (length(x) != data$lags + 1 || any(x != seq_along(x) - 1L) ||
          !is.integer(chain$pair_count) || length(chain$pair_count) != length(x) ||
          anyNA(chain$pair_count) || any(chain$pair_count < 0L) ||
          !is.character(chain$reason) || length(chain$reason) != length(x) ||
          any(is.na(chain$reason) == is.na(y)) ||
          any(!chain$reason[is.na(y)] %in% c("chain_too_short", "no_finite_pairs",
                                            "nonfinite_autocorrelation")))) fail()
    }
  }
  invisible(NULL)
}

#' @rdname JAGS_diagnostics
#' @export
bt_draw_diagnostic <- function(data, plot_type = "base", ...) {
  check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"), allow_NA = FALSE)
  overrides <- list(...)
  if (length(overrides) && (is.null(names(overrides)) || anyDuplicated(names(overrides)) ||
                            any(!names(overrides) %in% .bt_diagnostic_styles))) {
    .bt_diagnostics_unavailable("Only named diagnostic style options can change at drawing time.")
  }
  .bt_check_diagnostic_data(data)
  if (!length(data$panels)) return(invisible(NULL))
  if (length(overrides)) {
    data$style[names(overrides)] <- overrides
    .bt_check_diagnostic_data(data)
  }
  dots <- data$style
  dots$main <- .bt_diagnostic_title(dots$main)
  .bt_render_diagnostic(data$panels, dots, data$type, data$statistic != "value", plot_type)
}

.bt_render_diagnostic <- function(plot_data, dots, type, indicator_trace, plot_type) {
  n_chains <- length(plot_data[[1L]]$chains)
  if(length(dots[["col"]]) == 1)  dots$col  <- rep(dots$col, n_chains)
  if(length(dots[["lty"]]) == 1)  dots$lty  <- rep(dots$lty, n_chains)
  if(length(dots[["lwd"]]) == 1)  dots$lwd  <- rep(dots$lwd, n_chains)

  if(indicator_trace && !length(dots$main) %in% c(1L, length(plot_data))){
    .bt_diagnostics_unavailable("'main' must have length 1 or one title for each of the ",
                                length(plot_data), " indicator trace plots.")
  }

  plots <- list()

  for(i in seq_along(plot_data)){

    temp_dots <- dots
    if(indicator_trace && length(dots$main) > 1L) temp_dots$main <- dots$main[[i]]

    temp_dots[["xlab"]] <- if(length(temp_dots[["xlab"]]) > 1) temp_dots[["xlab"]][i] else temp_dots[["xlab"]]
    temp_dots[["ylab"]] <- if(length(temp_dots[["ylab"]]) > 1) temp_dots[["ylab"]][i] else temp_dots[["ylab"]]

    if(is.null(temp_dots[["xlim"]])) temp_dots$xlim <-  plot_data[[i]]$x_range
    if(is.null(temp_dots[["ylim"]])) temp_dots$ylim <-  plot_data[[i]]$y_range


    if(plot_type == "ggplot"){
      plots[[i]] <- .ggplot.prior_empty("simple", temp_dots)
    }else{
      .plot.prior_empty("simple", temp_dots)
    }

    for(j in seq_along(plot_data[[i]]$chains)){

      temp_args <- list()
      temp_args[["plot_data"]] <- plot_data[[i]]$chains[[j]]
      temp_args[["col"]]       <- dots[["col"]][j]
      temp_args[["lwd"]]       <- dots[["lwd"]][j]
      temp_args[["lty"]]       <- dots[["lty"]][j]

      if(indicator_trace){
        # a final one-draw switching batch has no rate and is not drawn
        finite <- is.finite(temp_args$plot_data$y)
        temp_args$plot_data$x <- temp_args$plot_data$x[finite]
        temp_args$plot_data$y <- temp_args$plot_data$y[finite]
      }
      if(indicator_trace && length(temp_args$plot_data$y) == 1L){
        point <- temp_args$plot_data
        if(plot_type == "ggplot"){
          plots[[i]] <- plots[[i]] + ggplot2::geom_point(
            data = data.frame(x = point$x, y = point$y),
            mapping = ggplot2::aes(x = .data$x, y = .data$y), colour = temp_args$col)
        }else{
          graphics::points(point$x, point$y, col = temp_args$col, pch = 16)
        }
      }else if(plot_type == "ggplot"){
        plots[[i]] <- plots[[i]] + do.call(switch(
          type,
          "density"         = .geom_diagnostics.density,
          "trace"           = .geom_diagnostics.trace,
          "autocorrelation" = .geom_diagnostics.autocorrelation
        ), temp_args)
      }else{
        do.call(switch(
          type,
          "density"         = .lines_diagnostics.density,
          "trace"           = .lines_diagnostics.trace,
          "autocorrelation" = .lines_diagnostics.autocorrelation
        ), temp_args)
      }

    }
  }


  # return the plots
  if(plot_type == "base"){
    return(invisible())
  }else if(plot_type == "ggplot"){
    if(indicator_trace) names(plots) <- names(plot_data)
    if(length(plots) == 1){
      plots <- plots[[1]]
    }
    return(plots)
  }


}

#' @rdname JAGS_diagnostics
JAGS_diagnostics_density         <- function(fit, parameter, plot_type = "base",
                                             xlim = NULL, n_points = 1000,
                                             transformations = NULL, transform_factors = FALSE,
                                             short_name = FALSE, parameter_names = FALSE, formula_prefix = TRUE, ...){

  JAGS_diagnostics(fit = fit, parameter = parameter, plot_type = plot_type, type = "density",
                   xlim = xlim, n_points = n_points,
                   transformations = transformations, transform_factors = transform_factors,
                   short_name = short_name, parameter_names = parameter_names, formula_prefix = formula_prefix, ...)
}

#' @rdname JAGS_diagnostics
JAGS_diagnostics_trace           <- function(fit, parameter, plot_type = "base",
                                             ylim = NULL,
                                             transformations = NULL, transform_factors = FALSE,
                                             short_name = FALSE, parameter_names = FALSE, formula_prefix = TRUE, ...,
                                             statistic = "value", batch_size = NULL){

  JAGS_diagnostics(fit = fit, parameter = parameter, plot_type = plot_type, type = "trace",
                   ylim = ylim, statistic = statistic, batch_size = batch_size,
                   transformations = transformations, transform_factors = transform_factors,
                   short_name = short_name, parameter_names = parameter_names, formula_prefix = formula_prefix, ...)
}

#' @rdname JAGS_diagnostics
JAGS_diagnostics_autocorrelation <- function(fit, parameter, plot_type = "base",
                                             lags = 30,
                                             transformations = NULL, transform_factors = FALSE,
                                             short_name = FALSE, parameter_names = FALSE, formula_prefix = TRUE, ...){

  JAGS_diagnostics(fit = fit, parameter = parameter, plot_type = plot_type, type = "autocorrelation",
                   lags = lags,
                   transformations = transformations, transform_factors = transform_factors,
                   short_name = short_name, parameter_names = parameter_names, formula_prefix = formula_prefix, ...)
}

.diagnostics_iterations <- function(chain){

  mcpar <- attr(chain, "mcpar", exact = TRUE)
  if(is.numeric(mcpar) && length(mcpar) == 3L && all(is.finite(mcpar))){
    return(seq(from = mcpar[1L], by = mcpar[3L], length.out = nrow(chain)))
  }
  seq_len(nrow(chain))
}

.diagnostics_plot_data                 <- function(fit, parameter, prior_list, transformations, transform_factors){

  check_list(transformations, "transformations", allow_NULL = TRUE)
  if(!is.null(transformations) && any(!sapply(transformations, function(trans)is.function(trans[["fun"]]))))
    stop("'transformations' must be list of functions in the 'fun' element.")

  model_samples_list <- .extract_posterior_samples(fit, as_list = TRUE)
  samples_chain <- lapply(seq_along(model_samples_list), function(i) {
    return(rep(i, nrow(model_samples_list[[i]])))
  })
  # the retained MCMC iteration of every draw (thinned and started chains
  # keep their original positions)
  samples_iter <- lapply(model_samples_list, .diagnostics_iterations)
  model_samples <- do.call(rbind, model_samples_list)

  # the transformation of the requested parameter applies to the columns the
  # call dispatches it to when the requested name is none of them (the omega
  # bins of a weightfunction, the PET or PEESE column of a bias prior)
  requested_parameter  <- parameter
  dispatched_to_columns <- FALSE

  # extract the relevant parameters
  if(is.prior.spike_and_slab(prior_list[[parameter]])){

    if(sum(model_samples[,colnames(model_samples) == paste0(parameter, "_indicator")] != 0) < 10)
      stop("The parameter with a spike and slab prior did not result in enough samples under the slab for producing a diagnostic figure.")

    # change the samples between conditional: the excluded rows of every
    # coefficient column of the parameter (the indexed columns of a factor)
    model_samples[
      model_samples[,colnames(model_samples) == paste0(parameter, "_indicator")] == 0,
      colnames(model_samples) == parameter | startsWith(colnames(model_samples), paste0(parameter, "["))] <- NA

    # modify the parameter list
    prior_list[[parameter]] <- .get_spike_and_slab_variable(prior_list[[parameter]])
  }

  # the prior giving the support of the diagnostics: the whole mixture of a
  # mixture prior (below, a factor mixture is reduced to a factor component,
  # which only resolves the dimensions and the coding of the columns)
  prior_support <- prior_list[[parameter]]

  # the draws of the point components of a mixture that also has a continuous
  # component are atoms, not part of its density: the kernel estimate drops
  # them like the spike of a spike-and-slab prior
  atom_rows <- NULL
  if(is.prior.mixture(prior_support) && !inherits(prior_support, "prior.bias_mixture")){
    is_atom <- vapply(prior_support, is.prior.point, logical(1))
    indicator_name <- paste0(parameter, "_indicator")
    if(any(is_atom) && !all(is_atom) && indicator_name %in% colnames(model_samples)){
      atom_rows <- model_samples[, indicator_name] %in% which(is_atom)
    }
  }

  if(is.prior.factor(prior_list[[parameter]]) || (is.prior.mixture(prior_list[[parameter]]) && any(sapply(prior_list[[parameter]], is.prior.factor)))){

    if(is.prior.mixture(prior_list[[parameter]])){
      prior_list[[parameter]] <- prior_list[[parameter]][[which(sapply(prior_list[[parameter]], is.prior.factor))[1]]]
    }

    if(.get_prior_factor_levels(prior_list[[parameter]]) > 1){
      model_samples <- model_samples[,paste0(parameter, "[", 1:.get_prior_factor_levels(prior_list[[parameter]]), "]"),drop = FALSE]
    }else{
      model_samples <- model_samples[,parameter,drop = FALSE]
    }
  }else if(is.prior.weightfunction(prior_list[[parameter]])){
    omega_cuts <- weightfunctions_mapping(list(prior_list[[parameter]]), cuts_only = TRUE)
    model_samples <- model_samples[,paste0("omega", "[", 2:(length(omega_cuts) - 1), "]"),drop = FALSE]
    dispatched_to_columns <- TRUE
  }else if(parameter == "omega" && !is.null(prior_list[["bias"]])){
    selection_priors <- .selection_prior_selection_priors(prior_list[["bias"]])
    model_samples <- model_samples[,paste0("omega", "[", 2:(length(weightfunctions_mapping(selection_priors, cuts_only = TRUE, one_sided = TRUE)) - 1), "]"),drop = FALSE]
    dispatched_to_columns <- TRUE
  }else if(is_prior_phacking(prior_list[[parameter]])){
    model_samples <- model_samples[,intersect(.phacking_report_parameter(prior_list[[parameter]]), colnames(model_samples)),drop = FALSE]
    dispatched_to_columns <- TRUE
  }else if(is_prior_bias(prior_list[[parameter]]) || inherits(prior_list[[parameter]], "prior.bias_mixture")){
    bias_parameters <- .selection_bias_parameter_names(prior_list[[parameter]], include_kind = FALSE)
    bias_parameters <- bias_parameters[bias_parameters != "omega"]
    if("omega" %in% .selection_bias_parameter_names(prior_list[[parameter]], include_kind = FALSE)){
      omega_cuts <- weightfunctions_mapping(.selection_prior_selection_priors(prior_list[[parameter]]), cuts_only = TRUE, one_sided = TRUE)
      bias_parameters <- c(paste0("omega", "[", 2:(length(omega_cuts) - 1), "]"), bias_parameters)
    }
    model_samples <- model_samples[,intersect(bias_parameters, colnames(model_samples)),drop = FALSE]
    dispatched_to_columns <- TRUE
  }else if(parameter %in% c("alpha", "pi_null") && !is.null(prior_list[["bias"]])){
    model_samples <- model_samples[,parameter,drop = FALSE]
  }else if(is.prior.vector(prior_list[[parameter]])){
    if(prior_list[[parameter]]$parameters[["K"]] > 1){
      model_samples <- model_samples[,paste0(parameter, "[", 1:prior_list[[parameter]]$parameters[["K"]], "]"),drop = FALSE]
    }else{
      model_samples <- model_samples[,parameter,drop = FALSE]
    }
  }else{
    if(is.prior.PET(prior_list[[parameter]])){
      parameter <- "PET"
    }else if(is.prior.PEESE(prior_list[[parameter]])){
      parameter <- "PEESE"
    }
    dispatched_to_columns <- !identical(parameter, requested_parameter)
    model_samples <- model_samples[,parameter,drop = FALSE]
  }

  # deal with bias mixture dispatching: a component of the bias prior takes
  # its support from the whole bias prior (a mixture or a single prior); a
  # single bias prior is wrapped in a named list, so that the blocks below
  # see a list of priors and never its fields
  if(parameter %in% c("PET", "PEESE", "omega", "alpha", "pi_null") && !is.null(prior_list[["bias"]])){
    prior_support   <- prior_list[["bias"]]
    prior_list      <- if(is.prior.mixture(prior_support)) prior_support else list(bias = prior_support)
    parameter_names <- parameter
  }else{
    prior_list      <- prior_list[parameter]
    parameter_names <- parameter
  }


  # mostly adapted from runjags_estimates_table
  # apply transformations
  if(dispatched_to_columns && !is.null(transformations[[requested_parameter]])){
    transformations <- stats::setNames(
      rep(list(transformations[[requested_parameter]]), ncol(model_samples)),
      colnames(model_samples)
    )
  }
  model_samples <- .apply_parameter_transformations(model_samples, transformations, prior_list, transform_factors)

  # transform meandif and orthonormal factors to differences
  model_samples <- .transform_factor_contrasts(model_samples, prior_list, transform_factors, transformations,
                                               with_label_parts = TRUE)
  created_parts <- attr(model_samples, "label_parts", exact = TRUE)
  attr(model_samples, "label_parts") <- NULL

  # extract parameter names from column names after transformations
  parameter_names <- colnames(model_samples)

  # the columns that the convergence roles of the fit declare structural (the
  # bins of fixed weights, the coefficients fixed by an ordered prior, ...) and
  # the draws agree: the density and autocorrelation diagnostics skip them
  is_structural <- .diagnostics_structural_columns(model_samples, .diagnostics_fit_coordinates(fit))

  # rename weightfunctions factor levels (special case that overrides)
  if(any(sapply(prior_list, is.prior.weightfunction)) && !is.prior.mixture(prior_list)){
    for(par in names(prior_list)[sapply(prior_list, is.prior.weightfunction)]){
      omega_cuts      <- weightfunctions_mapping(prior_list[par], cuts_only = TRUE)
      parameter_names <- sapply(1:(length(omega_cuts)-1), function(i)paste0("omega[",omega_cuts[i],",",omega_cuts[i+1],"]"))
      parameter_names <- parameter_names[-1]
    }
  }

  if(is.prior.mixture(prior_list) && parameter == "omega"){
    omega_cuts      <- weightfunctions_mapping(.selection_prior_selection_priors(prior_list), cuts_only = TRUE, one_sided = TRUE)
    parameter_names <- sapply(2:(length(omega_cuts)-1), function(i)paste0("omega[",omega_cuts[i],",",omega_cuts[i+1],"]"))
  }

  if(any(sapply(prior_list, is_prior_bias))){
    bias_prior <- prior_list[[which(sapply(prior_list, is_prior_bias))[1]]]
    if(.selection_prior_has_selection(bias_prior)){
      omega_cuts      <- weightfunctions_mapping(.selection_prior_selection_priors(bias_prior), cuts_only = TRUE, one_sided = TRUE)
      omega_names_old <- paste0("omega[", 1:(length(omega_cuts)-1), "]")
      omega_names     <- sapply(1:(length(omega_cuts)-1), function(i)paste0("omega[",omega_cuts[i],",",omega_cuts[i+1],"]"))
      parameter_names[parameter_names %in% omega_names_old] <- omega_names[match(parameter_names[parameter_names %in% omega_names_old], omega_names_old)]
    }
  }

  # label every column from its label parts; the columns are named by their
  # selectors
  column_parts <- .bt_estimates_column_parts(
    columns = parameter_names,
    fit     = fit,
    created = if(is.null(created_parts)) list() else created_parts
  )
  parameter_names <- .bt_label(column_parts, style = "selector")

  # attach the relevant attributes
  colnames(model_samples)          <- parameter_names
  attr(model_samples, "label_parts") <- column_parts
  attr(model_samples, "chain")     <- do.call(c, samples_chain)
  attr(model_samples, "iter")      <- do.call(c, samples_iter)
  attr(model_samples, "atom_rows") <- atom_rows
  attr(model_samples, "parameter") <- parameter
  attr(model_samples, "prior")     <- prior_support
  attr(model_samples, "structural") <- is_structural
  # Diagnostic transformations are validated against the selected parameter;
  # reflected KDE bounds are therefore no longer on the same support scale.
  attr(model_samples, "density_support_transformed") <- !is.null(transformations)

  return(model_samples)
}
.diagnostics_plot_data_density         <- function(plot_data, n_points, xlim){

  plot_data <- .diagnostics_drop_structural_columns(plot_data)
  chain <- attr(plot_data, "chain", exact = TRUE)
  prior <- attr(plot_data, "prior", exact = TRUE)
  atom_rows <- attr(plot_data, "atom_rows", exact = TRUE)
  if(!is.null(atom_rows)){
    plot_data[atom_rows, ] <- NA
  }
  .bt_diagnostics_validate_plot_data(
    plot_data,
    chain,
    diagnostic = "Density"
  )

  out   <- list()

  for(i in 1:ncol(plot_data)){

    bounds <- .diagnostics_density_bounds(
      prior          = prior,
      parameter      = attr(plot_data, "parameter", exact = TRUE),
      parameter_name = colnames(plot_data)[i]
    )
    bounds <- c(bounds[["lower"]], bounds[["upper"]])
    if(isTRUE(attr(plot_data, "density_support_transformed"))){
      bounds <- c(-Inf, Inf)
    }

    if(is.null(xlim)){
      x_range <- range(plot_data[,i], na.rm = TRUE)
    }else{
      x_range <- xlim
    }

    for(j in seq_along(unique(chain))){

      density_continuous <- .density_kde_boundary(
        x      = plot_data[chain == j,i],
        n      = n_points,
        from   = x_range[1],
        to     = x_range[2],
        bounds = bounds,
        na.rm  = TRUE
      )

      x_den <- density_continuous$x
      y_den <- density_continuous$y
      boundary_reflection <- isTRUE(attr(density_continuous, "boundary_reflection"))

      temp_density    <- list(
        call    = call("density"),
        bw      = density_continuous$bw,
        n       = n_points,
        x       = x_den,
        y       = y_den
      )

      class(temp_density) <- c("density")
      attr(temp_density, "x_range")        <- range(x_den)
      attr(temp_density, "y_range")        <- c(0, max(y_den))
      attr(temp_density, "chain")          <- j
      attr(temp_density, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
      attr(temp_density, "parameter_name") <- colnames(plot_data)[i]
      if(boundary_reflection){
        attr(temp_density, "boundary_reflection") <- TRUE
      }

      out[[colnames(plot_data)[[i]]]][[j]] <- temp_density
    }

    attr(out[[colnames(plot_data)[[i]]]], "x_range")        <- x_range
    attr(out[[colnames(plot_data)[[i]]]], "y_range")        <- c(0, max(sapply(out[[i]], function(x) attr(x, "y_range", exact = TRUE))))
    attr(out[[colnames(plot_data)[[i]]]], "chains")         <- length(unique(chain))
    attr(out[[colnames(plot_data)[[i]]]], "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
    attr(out[[colnames(plot_data)[[i]]]], "parameter_name") <- colnames(plot_data)[i]
  }

  attr(out, "chains")         <- length(unique(chain))
  attr(out, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
  attr(out, "parameter_name") <- colnames(plot_data)
  attr(out, "label_parts")    <- attr(plot_data, "label_parts", exact = TRUE)

  return(out)
}

.diagnostics_density_bounds <- function(prior, parameter, parameter_name){

  # the 'bias' diagnostics of a selection prior (a bias mixture or a single
  # composed, weightfunction or p-hacking prior) show one column per component
  # parameter, and every column takes the bounds of its own component
  if(.diagnostics_is_selection_prior(prior) && identical(parameter, "bias")){
    component <- sub("\\[.*$", "", parameter_name)
    if(component %in% c("omega", "alpha", "pi_null", "PET", "PEESE")){
      return(.diagnostics_prior_bounds(prior, component))
    }
    if(is_prior_bias(prior)){
      return(list(lower = -Inf, upper = Inf))
    }
  }

  return(.diagnostics_prior_bounds(prior, parameter))
}

.diagnostics_prior_bounds <- function(prior, parameter){

  is_selection_prior <- .diagnostics_is_selection_prior(prior)

  if(is.prior.weightfunction(prior)){
    return(.weightfunction_weights_truncation(prior$weights))
  }

  if(is_selection_prior && parameter == "omega"){
    selection_priors <- .selection_prior_selection_priors(prior)
    if(length(selection_priors) == 0L){
      return(list(lower = 1, upper = 1))
    }
    upper <- max(vapply(selection_priors, function(x){
      .weightfunction_weights_truncation(x$weights)$upper
    }, numeric(1)))
    return(list(lower = 0, upper = upper))
  }

  if(is_selection_prior && parameter == "alpha"){
    return(list(lower = 0, upper = 1))
  }

  # the PET (PEESE) column of a mixture lives on the union of the truncations
  # of its PET (PEESE) components
  if(is_selection_prior && is.prior.mixture(prior) && parameter %in% c("PET", "PEESE")){
    is_branch     <- if(parameter == "PET") is.prior.PET else is.prior.PEESE
    branch_priors <- prior[vapply(prior, is_branch, logical(1))]
    if(length(branch_priors) > 0L){
      return(list(
        lower = min(vapply(branch_priors, function(x) x$truncation[["lower"]], numeric(1))),
        upper = max(vapply(branch_priors, function(x) x$truncation[["upper"]], numeric(1)))
      ))
    }
  }

  if(is_prior_phacking(prior) && !parameter %in% c("alpha", "pi_null")){
    parameter <- .phacking_report_parameter(prior)
  }

  if(is_selection_prior && parameter == "pi_null"){
    phacking_priors <- .selection_prior_phacking_priors(prior)
    if(length(phacking_priors) > 0L){
      upper <- max(vapply(phacking_priors, function(x){
        phack_backend_constants(x$form, x$source, x$destination, target = x$target)$pi_null_per_alpha
      }, numeric(1)))
      return(list(lower = 0, upper = upper))
    }
    return(list(lower = 0, upper = Inf))
  }

  if(is_prior_phacking(prior) || is_prior_bias(prior)){
    return(list(lower = 0, upper = 1))
  }

  if(is.prior.simplex(prior)){
    return(list(lower = 0, upper = 1))
  }

  if(is.prior.mixture(prior)){
    # the support of a mixture is the union of the continuous supports of its
    # components: a point (or a none) is an atom and no part of the support, a
    # simple component brings its truncation, and a factor component that is
    # not simple (orthonormal, meandif, ordered) the real line; components of
    # other kinds (the publication bias components) are no support of the
    # parameter
    is_atom   <- vapply(prior, function(x) is.prior.point(x) || is.prior.none(x), logical(1))
    is_simple <- vapply(prior, is.prior.simple, logical(1)) & !is_atom
    is_line   <- vapply(prior, is.prior.factor, logical(1)) & !is_atom & !is_simple
    prior_lower <- c(vapply(prior[is_simple], function(x) x$truncation[["lower"]], numeric(1)), rep(-Inf, sum(is_line)))
    prior_upper <- c(vapply(prior[is_simple], function(x) x$truncation[["upper"]], numeric(1)), rep(Inf, sum(is_line)))
    if(length(prior_lower) > 0L){
      return(list(lower = min(prior_lower), upper = max(prior_upper)))
    }

    # without a continuous component the atoms are all there is
    locations <- vapply(prior[vapply(prior, is.prior.point, logical(1))], function(x) x$parameters[["location"]], numeric(1))
    if(length(locations) == 0L){
      return(list(lower = -Inf, upper = Inf))
    }
    return(list(lower = min(locations), upper = max(locations)))
  }

  if(is.prior.point(prior)){
    return(list(lower = prior$parameters[["location"]], upper = prior$parameters[["location"]]))
  }

  return(list(lower = prior$truncation[["lower"]], upper = prior$truncation[["upper"]]))
}

.diagnostics_is_selection_prior <- function(prior){

  if(is.prior.weightfunction(prior) || is_prior_phacking(prior) || is_prior_bias(prior)){
    return(TRUE)
  }

  if(is.prior.mixture(prior)){
    return(any(vapply(prior, function(x){
      is.prior.none(x) || is.prior.PET(x) || is.prior.PEESE(x) ||
        is.prior.weightfunction(x) || is_prior_phacking(x) || is_prior_bias(x)
    }, logical(1))))
  }

  FALSE
}
.diagnostics_plot_data_trace           <- function(plot_data, n_points, ylim){

  chain <- attr(plot_data, "chain", exact = TRUE)
  iter  <- attr(plot_data, "iter", exact = TRUE)
  x_range <- attr(plot_data, "iter_range", exact = TRUE)
  if(is.null(x_range)) x_range <- range(iter)

  out   <- list()

  for(i in 1:ncol(plot_data)){

    if(is.null(ylim)){
      y_range <- range(plot_data[,i], na.rm = TRUE)
    }else{
      y_range <- ylim
    }
    for(j in seq_along(unique(chain))){

      temp_x       <- iter[chain == j]
      temp_y       <- plot_data[chain == j,i]

      temp_chain <- list(
        x       = temp_x,
        y       = temp_y
      )

      class(temp_chain) <- c("BayesTools_chain")
      attr(temp_chain, "x_range")        <- x_range
      attr(temp_chain, "y_range")        <- y_range
      attr(temp_chain, "chain")          <- j
      attr(temp_chain, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
      attr(temp_chain, "parameter_name") <- colnames(plot_data)[i]

      out[[colnames(plot_data)[[i]]]][[j]] <- temp_chain
    }

    attr(out[[colnames(plot_data)[[i]]]], "x_range")        <- x_range
    attr(out[[colnames(plot_data)[[i]]]], "y_range")        <- y_range
    attr(out[[colnames(plot_data)[[i]]]], "chains")         <- length(unique(chain))
    attr(out[[colnames(plot_data)[[i]]]], "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
    attr(out[[colnames(plot_data)[[i]]]], "parameter_name") <- colnames(plot_data)[i]
  }

  attr(out, "chains")         <- length(unique(chain))
  attr(out, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
  attr(out, "parameter_name") <- colnames(plot_data)
  attr(out, "label_parts")    <- attr(plot_data, "label_parts", exact = TRUE)

  return(out)
}
.diagnostics_plot_data_autocorrelation <- function(plot_data, n_points, lags){

  plot_data <- .diagnostics_drop_structural_columns(plot_data)
  chain <- attr(plot_data, "chain", exact = TRUE)
  .bt_diagnostics_validate_plot_data(
    plot_data,
    chain,
    diagnostic = "Autocorrelation"
  )

  out   <- list()

  for(i in 1:ncol(plot_data)){

    for(j in seq_along(unique(chain))){

      values <- plot_data[chain == j,i]
      autocorrelation <- stats::acf(values, lag.max = lags, plot = FALSE, na.action = stats::na.pass)
      temp_x <- 0:lags
      temp_y <- rep(NA_real_, length(temp_x))
      returned_lags <- as.integer(round(as.numeric(autocorrelation$lag)))
      temp_y[returned_lags + 1L] <- as.numeric(autocorrelation$acf[, , 1L])
      temp_y[!is.finite(temp_y)] <- NA_real_
      n <- length(values)
      finite <- is.finite(values)
      pair_count <- vapply(temp_x, function(lag){
        if(lag >= n) return(0L)
        positions <- seq_len(n - lag)
        sum(finite[positions] & finite[lag + positions])
      }, integer(1))
      unavailable <- is.na(temp_y)
      reason <- rep(NA_character_, length(temp_x))
      reason[unavailable] <- ifelse(temp_x[unavailable] >= n, "chain_too_short",
        ifelse(pair_count[unavailable] == 0L, "no_finite_pairs", "nonfinite_autocorrelation"))
      if(any(unavailable)){
        warning(warningCondition(
          paste0("Autocorrelation diagnostics for '", colnames(plot_data)[i],
            "' in chain ", j, " are unavailable at lag(s) ",
            paste(temp_x[unavailable], collapse = ", "),
            ": the retained chain is too short, has insufficient finite observation pairs, or produced a nonfinite autocorrelation. These lag values were set to NA; original iteration spacing was retained."),
          call = NULL,
          class = c("BayesTools_autocorrelation_unavailable", "BayesTools_plot_condition"),
          parameter = colnames(plot_data)[i], chain = j,
          unavailable_lags = temp_x[unavailable], pair_count = pair_count[unavailable],
          reason = reason[unavailable]
        ))
      }

      temp_autocor <- list(
        x       = temp_x,
        y       = temp_y
      )

      class(temp_autocor) <- c("BayesTools_autocorrelation")
      attr(temp_autocor, "x_range")        <- range(temp_x)
      attr(temp_autocor, "y_range")        <- range(c(0, temp_y[is.finite(temp_y)]))
      attr(temp_autocor, "pair_count")     <- pair_count
      attr(temp_autocor, "unavailability_reason") <- reason
      attr(temp_autocor, "chain")          <- j
      attr(temp_autocor, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
      attr(temp_autocor, "parameter_name") <- colnames(plot_data)[i]

      out[[colnames(plot_data)[[i]]]][[j]] <- temp_autocor
    }

    attr(out[[colnames(plot_data)[[i]]]], "x_range")        <- range(unlist(lapply(out[[i]], function(x) attr(x, "x_range"))))
    attr(out[[colnames(plot_data)[[i]]]], "y_range")        <- range(unlist(lapply(out[[i]], function(x) attr(x, "y_range", exact = TRUE))))
    attr(out[[colnames(plot_data)[[i]]]], "chains")         <- length(unique(chain))
    attr(out[[colnames(plot_data)[[i]]]], "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
    attr(out[[colnames(plot_data)[[i]]]], "parameter_name") <- colnames(plot_data)[i]
  }

  attr(out, "chains")         <- length(unique(chain))
  attr(out, "parameter")      <- attr(plot_data, "parameter", exact = TRUE)
  attr(out, "parameter_name") <- colnames(plot_data)
  attr(out, "label_parts")    <- attr(plot_data, "label_parts", exact = TRUE)

  return(out)
}

# The parameter coordinates of a fit, which carry the convergence role of every
# coordinate; NULL for a fit without a parameter map (only an internal caller
# can supply one, JAGS_diagnostics() requires the fit contract).
.diagnostics_fit_coordinates <- function(fit){

  if(!inherits(fit, "BayesTools_fit") || is.null(attr(fit, "parameter_map", exact = TRUE))){
    return(NULL)
  }

  parameter_coordinates(fit)
}

# The columns of the diagnostic samples that the convergence roles of the fit
# declare structural (constants of the prior, see
# .bt_parameter_coordinates_convergence_roles()) and that are constant in the
# draws. A declared constant that varies is a sample to diagnose, not a
# structural constant.
.diagnostics_structural_columns <- function(model_samples, coordinates){

  structural <- rep(FALSE, ncol(model_samples))
  if(is.null(coordinates)){
    return(structural)
  }

  roles <- coordinates$convergence_role[match(colnames(model_samples), coordinates$coordinate_name)]
  declared <- which(roles %in% "structural")
  structural[declared] <- vapply(declared, function(i){
    all(is.finite(model_samples[, i])) && length(unique(model_samples[, i])) == 1L
  }, logical(1))

  structural
}

# The diagnostic samples without their structural columns, with the attributes
# of the samples; a sample without the flag is returned as is.
.diagnostics_drop_structural_columns <- function(plot_data){

  structural <- attr(plot_data, "structural", exact = TRUE)
  if(!any(structural)){
    return(plot_data)
  }

  out <- plot_data[, !structural, drop = FALSE]
  for(name in setdiff(names(attributes(plot_data)), c("dim", "dimnames", "label_parts", "structural"))){
    attr(out, name) <- attr(plot_data, name, exact = TRUE)
  }
  attr(out, "label_parts") <- attr(plot_data, "label_parts", exact = TRUE)[!structural]
  attr(out, "structural")  <- structural[!structural]

  out
}

# Diagnostics that cannot be drawn from the posterior samples: class
# BayesTools_plot_condition (the family of plot conditions).
.bt_diagnostics_unavailable <- function(...){

  stop(structure(
    list(message = paste0(...), call = NULL),
    class = c("BayesTools_plot_condition", "error", "condition")
  ))
}

.bt_diagnostics_validate_plot_data <- function(
    plot_data,
    chain,
    diagnostic){

  if(ncol(plot_data) == 0L || nrow(plot_data) == 0L){
    .bt_diagnostics_unavailable(
      diagnostic,
      " diagnostics require at least one parameter with posterior samples. ",
      "Check that 'parameter' names a monitored parameter of the fit."
    )
  }
  if(length(chain) != nrow(plot_data)){
    stop(
      "Diagnostic chain metadata must identify every posterior sample.",
      call. = FALSE
    )
  }
  for(parameter in colnames(plot_data)){
    for(chain_id in unique(chain)){
      values <- plot_data[chain == chain_id, parameter]
      finite_values <- values[is.finite(values)]
      if(length(finite_values) < 2L){
        .bt_diagnostics_unavailable(
          diagnostic,
          " diagnostics for '", parameter, "' in chain ", chain_id,
          " require at least two finite posterior samples. ",
          "Use type = \"trace\" to inspect the chain."
        )
      }
      if(length(unique(finite_values)) < 2L){
        .bt_diagnostics_unavailable(
          diagnostic,
          " diagnostics for '", parameter, "' in chain ", chain_id,
          " are unavailable because the posterior samples are constant. ",
          "Use type = \"trace\" to inspect the chain."
        )
      }
    }
  }
  invisible(TRUE)
}


.lines_diagnostics.density         <- function(plot_data, ...){
  .lines.prior.simple(plot_data, ...)
}
.lines_diagnostics.trace           <- .lines_diagnostics.density
.lines_diagnostics.autocorrelation <- function(plot_data, ...){

  dots      <- list(...)
  col       <- if(!is.null(dots[["col"]])) dots[["col"]] else .plot.prior_settings()[["col"]]
  finite <- is.finite(plot_data$y)

  graphics::rect(
    xleft   = plot_data$x[finite] + 0.075 - 0.5,
    ybottom = 0,
    xright  = plot_data$x[finite] + 0.925 - 0.5,
    ytop    = plot_data$y[finite],
    col     = col)

  return(invisible())
}

.geom_diagnostics.density         <- function(plot_data, ...){
  .geom_prior.simple(plot_data, ...)
}
.geom_diagnostics.trace           <- .geom_diagnostics.density
.geom_diagnostics.autocorrelation <- function(plot_data, ...){

  dots      <- list(...)
  col       <- if(!is.null(dots[["col"]])) dots[["col"]] else .plot.prior_settings()[["col"]]
  finite <- is.finite(plot_data$y)

  geom <- ggplot2::geom_bar(
    # Retain the unit-lag width when finite display lags are widely separated.
    width = 0.9,
    data    = data.frame(
      x = plot_data$x[finite],
      y = plot_data$y[finite]),
    mapping = ggplot2::aes(
      x      = .data[["x"]],
      weight = .data[["y"]]),
    color = col, fill = col)

  return(geom)
}
