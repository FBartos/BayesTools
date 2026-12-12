#' @title Prints a prior object
#'
#' @param x a prior
#' @param short_name whether prior distribution names should be
#' shorted
#' @param parameter_names whether parameter names should be
#' printed
#' @param plot to return \link[base]{bquote} formatted
#'   prior name for plotting.
#' @param digits_estimates number of decimals to be displayed
#'   for printed parameters.
#' @param silent to silently return the print message.
#' @param ... additional arguments
#'
#' @details A weightfunction prior, or a publication-bias prior with a
#' weightfunction component, prints the specification of its
#' \code{\link{selection_model}} after the prior name only when that
#' specification differs from the default \code{selection_model()}. The
#' branches of a bias-prior mixture are numbered by their position.
#'
#' @examples
#' # create some prior distributions
#' p0 <- prior(distribution = "point",  parameters = list(location = 0))
#' p1 <- prior(distribution = "normal", parameters = list(mean = 0, sd = 1))
#'
#' # print them
#' p0
#' p1
#'
#' # use short names
#' print(p1, short_name = TRUE)
#'
#' # print parameter names
#' print(p1, parameter_names = TRUE)
#'
#' # generate bquote plotting syntax
#' plot(0, main = print(p1, plot = TRUE))
#'
#' @return \code{print.prior} invisibly returns the print statement.
#'
#' @seealso [prior()]
#' @rdname print.prior
#' @export
print.prior <- function(x, short_name = FALSE, parameter_names = FALSE, plot = FALSE,
                        digits_estimates = 2, silent = FALSE, ...){

  .check_prior(x, "x", allow_expressions = TRUE, allow_regularized = TRUE)
  check_bool(short_name, "short_name")
  check_bool(parameter_names, "parameter_names")
  check_int(digits_estimates, "digits_estimates", lower = 0)
  check_bool(plot, "plot")
  check_bool(silent, "silent")

  if(plot){
    silent <- TRUE
  }

  dots <- list(...)
  if(is.null(dots[["inline"]])){
    inline <- FALSE
  }else{
    inline <- dots[["inline"]]
    check_bool(inline, "inline")
  }

  if(.is_prior_expression(x)){
    x <- .prior_expression_to_character(x, jags = FALSE)
  }

  if(identical(x[["distribution"]], "hyper_g")){
    output <- paste0("Hyper-g(a = ", x$parameters$a, ", n = ", x$parameters$n, ")")
  }else if(identical(x[["distribution"]], "g_normal")){
    output <- "Normal under shared g"
  }else if(is.prior.regularized(x) || is.prior.regularized_term(x)){
    output <- .print_prior_regularized(x, digits_estimates, short_name)
  }else if(is.prior.none(x)){
    output <- .print.prior.none(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is.prior.improper(x)){
    output <- .print.prior.improper(x, plot)
  }else if(is.prior.R2(x)){
    output <- .print.prior.R2(x, short_name, digits_estimates)
  }else if(is.prior.R2_budget(x)){
    output <- .print.prior.R2_budget(x, short_name, digits_estimates)
  }else if(is.prior.ordered(x) && !is.prior.mixture(x)){
    # a mixture of bound ordered containers also carries the ordered class
    output <- .print.prior.ordered(x, short_name, parameter_names, plot, digits_estimates, silent, inline)
  }else if(is.prior.simple(x) || is.prior.vector(x)){
    output <- .print.prior.simple(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is.prior.weightfunction(x)){
    output <- .print.prior.weightfunction(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is_prior_phacking(x)){
    output <- .print.prior.phacking(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is_prior_bias(x)){
    output <- .print.prior.bias(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is.prior.spike_and_slab(x)){
    output <- .print.prior.spike_and_slab(x, short_name, parameter_names, plot, digits_estimates, silent)
  }else if(is.prior.mixture(x)){
    output <- .print.prior.mixture(x, short_name, parameter_names, plot, digits_estimates, silent, inline)
  }


  if(!silent){
    cat(output)
    if(!short_name && !inline){
      models <- if(inherits(x, "prior.bias_mixture")){
        lapply(x, selection_model_spec)
      }else if(is.prior.weightfunction(x) || is_prior_bias(x)){
        list(selection_model_spec(x))
      }else{
        list()
      }
      # the block is shown for a selection model that differs from the default
      # selection_model(), so that a default weightfunction prints as before
      for(i in seq_along(models)){
        if(!is.null(models[[i]]) && !identical(models[[i]], selection_model())){
          cat("\n")
          if(length(models) > 1L){
            cat("Prior branch ", i, "\n", sep = "")
          }
          print(models[[i]])
        }
      }
    }
  }
  return(invisible(output))
}

#' @rdname selection_model
#' @order 4
#' @export
print.selection_model <- function(x, ...){

  check_selection_model(x, name = "x")
  source_description <- c(
    condition = "retain unknown effects during normalization",
    integrate = "average effects before normalization"
  )
  sampling_description <- c(
    condition = "retain full unknown error vector during normalization",
    integrate = "average full error vector before normalization"
  )
  rule_description <- c(
    product = "Product of estimate weights",
    best = "Weight of the best p-value"
  )
  group <- if(x[["weight_rule"]] == "product"){
    "unused for the product rule"
  }else if(is.null(x[["group"]])){
    "automatic (resolved when data are bound)"
  }else{
    paste0("'", x[["group"]], "' (unresolved data column)")
  }
  cat(paste0(
    "Selection model:\n",
    "  Estimate random effects: ", x[["estimate_random_effects"]], " (",
    source_description[[x[["estimate_random_effects"]]]], ").\n",
    "  Other random effects: ", x[["other_random_effects"]], " (",
    source_description[[x[["other_random_effects"]]]], ").\n",
    "  Known sampling error: ", x[["known_sampling_variance"]], " (",
    sampling_description[[x[["known_sampling_variance"]]]], ").\n",
    "  Weight rule: ", x[["weight_rule"]], " (",
    rule_description[[x[["weight_rule"]]]], ").\n",
    "  Group: ", group, ".\n",
    "  Sources are resolved when model data are bound.\n"
  ))
  invisible(x)
}

# An R2 term prints its budget: the law, the Beta shapes of the total R-squared
# in the model, and the term's Dirichlet concentration out of the total.
.print.prior.R2             <- function(x, short_name, digits_estimates){

  law <- switch(x$law, exact = "exact", normal = "normal", laplace = "Laplace")
  if(!isTRUE(x$bound)){
    return(paste0("R2 ", law, ": budget '", x$budget$name, "', alpha = ", format(round(x$alpha, digits_estimates))))
  }
  round_value <- function(value) format(round(value, digits_estimates))
  share <- if(x$n_units > 1L){
    paste0(round_value(sum(x$shapes$alpha[x$units])), " of ", round_value(x$shapes$A))
  }else{
    "1 of 1"
  }
  # (a term that no gate or spike closes is always included, under either
  # gate_action)
  gated <- if(.bt_R2_term_closable(x)){
    if(.bt_R2_dilution_needs_prior(x$core$gates)) ", inclusion probability unavailable" else
      paste0(", included with probability ",
             round_value(.bt_R2_gate_marginals(x$core$gates, x$core$terms)$open[[x$term]]))
  }
  if(short_name){
    return(paste0("R2 ", law, "(", round_value(x$shapes$a), ", ", round_value(x$shapes$b), "; ", share, ")",
      if(!is.null(gated)) " gated"))
  }
  # the terms of the budget (resolved from the formula for a budget without
  # explicit terms)
  terms <- paste(.bt_inline_display(gsub("__xXx__", ":", x$budget$terms, fixed = TRUE)), collapse = ", ")
  paste0("R2 ", law, ": R2 ~ Beta(", round_value(x$shapes$a), ", ", round_value(x$shapes$b),
    "), allocation ", share, gated, " (budget '", x$budget$name, "': ", terms, ")",
    if(!is.null(.bt_fi_info(x))) paste0(", ", x$core$convention, " total, ",
      if(.bt_R2_removes(x$core)) "remove" else "redistribute", ", dilution ", format(.bt_fi_info(x)$joint$omega)))
}

# The core of a gated or spiked budget prints its total: zero with the
# probability of the budget null, the Beta slab of the full model otherwise.
.print.prior.R2_budget      <- function(x, short_name, digits_estimates){

  round_value <- function(value) format(round(value, digits_estimates))
  # a component of the law of the realized total under "remove": the open sets
  # of one concentration
  if(.bt_R2_is_total_state(x)){
    state <- x$total_state
    slab <- paste0("Beta(", round_value(state$a), ", ", round_value(state$b), ")")
    share <- paste0(round_value(state$open), " of ", round_value(state$A))
    if(short_name){
      return(paste0("R2 realized(", slab, "; ", share, ")"))
    }
    return(paste0("R2 realized total of budget '", x$name, "': R2 ~ ", slab, " in the full model, open allocation ",
                  share))
  }
  # the empty configuration under "remove" (no declared term of the budget in
  # the formula) is never on
  empty <- .bt_R2_core_empty(x)
  null <- if(empty) 1 else if(.bt_R2_dilution_needs_prior(x$gates)){
    if(!is.null(x$gates$spike) || !x$gates$all_gated) .bt_R2_spike_off(x$gates) else NA_real_
  }else .bt_R2_gate_marginals(x$gates, x$terms)$null
  null_label <- if(is.na(null)) "unavailable" else round_value(null)
  slab <- paste0("Beta(", round_value(x$shapes$a), ", ", round_value(x$shapes$b), ")")
  # the exponent of a diluted gate law
  omega <- if(!is.null(.bt_fi_info(x))) .bt_fi_info(x)$joint$omega else x$gates$dilution$omega
  dilution <- if(!is.null(omega)) paste0("dilution ", format(omega))
  # under "remove" every model keeps the prior of the full model
  removes <- .bt_R2_removes(x)
  if(short_name){
    return(paste0("R2 gated(", null_label, "; ", slab, if(!is.null(dilution)) paste0("; ", dilution),
                  if(removes) "; remove", ")"))
  }
  # with a spike-and-slab total the Beta law is the slab, given that the
  # budget is included (the full-model total is zero under the spike)
  spike <- if(!is.null(x$gates$spike)) paste0(" given that the budget is included (excluded by the spike with ",
    "probability ", round_value(.bt_R2_spike_off(x$gates)), ")")
  paste0("R2 gated budget '", x$name, "': R2 = 0 with probability ", null_label,
    if(empty) " (no declared term of the budget is in the formula)",
    ", R2 ~ ", slab, " in the full model", spike, if(!is.null(dilution)) paste0(", ", dilution),
    if(removes) ", the shares of closed and absent terms removed")
}

.print.prior.ordered        <- function(x, short_name, parameter_names, plot, digits_estimates, silent, inline = FALSE){

  # a mixture total prints on one line when the container does (table cells)
  total <- print(x$total, short_name, parameter_names, plot = FALSE, digits_estimates, silent = TRUE,
                 inline = inline)
  allocation <- switch(
    x$allocation$type,
    "default_dirichlet" = "Dirichlet(1, ...)",
    "fixed" = paste0("fixed(", paste0(round(x$allocation$weights, digits_estimates), collapse = ", "), ")"),
    "dirichlet" = paste0("Dirichlet(", paste0(round(x$allocation$alpha, digits_estimates), collapse = ", "), ")"),
    "by_factor" = "factor-specific",
    "allocation"
  )

  out <- paste0(
    "ordered ", x$contrast, ": total ~ ",
    total,
    ", allocation ~ ",
    allocation
  )

  if(plot){
    return(out)
  }

  out
}

.print.prior.simple         <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  # check whether the range was truncated (before the object is modified)
  if(is.prior.vector(x)){
    needs_truncation <- FALSE
  }else{
    needs_truncation <- !.is_prior_default_range(x)
  }

  # deal with exceptions - Cauchy is passed as T
  if(x[["distribution"]] == "t" && x[["parameters"]][["df"]] == 1){
      x[["distribution"]] <- "Cauchy"
      x[["parameters"]]   <- list(
        location = x[["parameters"]][["location"]],
        scale    = x[["parameters"]][["scale"]])
  }else if(x[["distribution"]] == "mt" && x[["parameters"]][["df"]] == 1){
    x[["distribution"]] <- "mCauchy"
    x[["parameters"]]   <- list(
      location = x[["parameters"]][["location"]],
      scale    = x[["parameters"]][["scale"]])
  }

  ### prepare prior name
  if(short_name){
    out_name <- switch(
      x[["distribution"]],
      "normal"       = "N",
      "laplace"      = "L",
      "lognormal"    = "Ln",
      "t"            = "T",
      "Cauchy"       = "C",
      "gamma"        = "G",
      "invgamma"     = "Ig",
      "point"        = "S",
      "beta"         = "B",
      "bernoulli"    = "Br",
      "exp"          = "E",
      "uniform"      = "U",
      "moment"       = "MOM",
      "invmoment"    = "iMOM",
      "mnormal"      = "mN",
      "mt"           = "mT",
      "mCauchy"      = "mC",
      "mpoint"       = "mS",
      "dirichlet"    = "Dir"
    )
  }else{
    out_name <- switch(
      x[["distribution"]],
      "normal"       = "Normal",
      "laplace"      = "Laplace",
      "lognormal"    = "Lognormal",
      "t"            = "Student-t",
      "Cauchy"       = "Cauchy",
      "gamma"        = "Gamma",
      "invgamma"     = "InvGamma",
      "point"        = "Spike",
      "beta"         = "Beta",
      "bernoulli"    = "Bernoulli",
      "exp"          = "Exponential",
      "uniform"      = "Uniform",
      "moment"       = "Moment",
      "invmoment"    = "InvMoment",
      "mnormal"      = "mNormal",
      "mt"           = "mStudent-t",
      "mCauchy"      = "mCauchy",
      "mpoint"       = "mSpike",
      "dirichlet"    = "Dirichlet"
    )
  }

  # add prefix
  if(is.prior.PET(x)){
    out_prefix <- "PET ~ "
  }else if(is.prior.PEESE(x)){
    out_prefix <- "PEESE ~ "
  }else if(is.prior.treatment(x)){
    out_prefix <- "treatment contrast: "
  }else if(is.prior.orthonormal(x)){
    out_prefix <- "orthonormal contrast: "
  }else if(is.prior.meandif(x)){
    out_prefix <- "mean difference contrast: "
  }else if(is.prior.independent(x)){
    out_prefix <- "independent contrast: "
  }else{
    out_prefix <- NULL
  }

  # remove the dimensions parameter from multivariate prior distributions
  force_parameter_names <- FALSE
  if(is.prior.vector(x)){
    x[["parameters"]] <- x[["parameters"]][names(x[["parameters"]]) != "K"]
  }else if(x[["distribution"]] == "moment"){
    default_order    <- isTRUE(all.equal(x[["parameters"]][["order"]], 1))
    default_location <- isTRUE(all.equal(x[["parameters"]][["location"]], 0))
    parameter_order <- "mode"
    if(!default_order){
      parameter_order <- c(parameter_order, "order")
    }
    if(!default_location){
      parameter_order <- c(parameter_order, "location")
    }
    force_parameter_names <- !default_order || !default_location
    x[["parameters"]] <- x[["parameters"]][parameter_order]
  }else if(x[["distribution"]] == "invmoment"){
    default_order    <- isTRUE(all.equal(x[["parameters"]][["order"]], 1))
    default_location <- isTRUE(all.equal(x[["parameters"]][["location"]], 0))
    parameter_order <- "mode"
    if(!default_order){
      parameter_order <- c(parameter_order, "order")
    }
    parameter_order <- c(parameter_order, "df")
    if(!default_location){
      parameter_order <- c(parameter_order, "location")
    }
    force_parameter_names <- !default_order || !default_location
    x[["parameters"]] <- x[["parameters"]][parameter_order]
  }
  if(force_parameter_names){
    parameter_names <- TRUE
  }

  ### prepare prior parameters
  # round the parameters and truncation for printing
  for(i in seq_along(x[["parameters"]])){
    if(!is.character(x[["parameters"]][[i]])){
      x[["parameters"]][[i]] <- round(x[["parameters"]][[i]], digits_estimates)
    }
  }
  for(i in seq_along(x[["truncation"]])){
    # a point prior with an expression location stores the expression as its truncation
    if(is.numeric(x[["truncation"]][[i]])){
      x[["truncation"]][[i]] <- round(x[["truncation"]][[i]], digits_estimates)
    }
  }

  if(parameter_names){
    out_parameters <- paste(sapply(seq_along(x[["parameters"]]), function(i){
      paste0(names(x[["parameters"]])[i], " = ", x[["parameters"]][[i]])
    }), collapse = ", ")
  }else{
    out_parameters <- paste(sapply(seq_along(x[["parameters"]]), function(i){
      x[["parameters"]][[i]]
    }), collapse = ", ")
  }


  ### prepare prior truncation
  if(needs_truncation){
    out_truncation <- paste(x[["truncation"]], collapse = ", ")
  }else{
    out_truncation <- NULL
  }


  ### combine the results together
  if(!plot){
    output <- paste0(
      if(!is.null(out_prefix)) out_prefix,
      out_name,
      if(!is.null(out_parameters)) paste0("(", out_parameters, ")"),
      if(!is.null(out_truncation)) paste0("[", out_truncation, "]"))
  }else{
    output <- bquote(
      .(if(!is.null(out_prefix)){ out_prefix }else{ bquote() } )*
        italic(.(out_name))*
        .(if(!is.null(out_parameters)){ paste0("(", out_parameters, ")") }else{ bquote() } )*
        .(if(!is.null(out_truncation)){
          if(is.infinite(x[["truncation"]][["lower"]])){
            bquote(""["["*-infinity*", "*.(x[["truncation"]][["upper"]])*"]"])
          }else if(is.infinite(x[["truncation"]][["upper"]])){
            bquote(""["["*.(x[["truncation"]][["lower"]])*", "*infinity*"]"])
          }else{
            bquote(""[.(paste0("[", out_truncation, "]"))])
          }
        }else{ bquote() })
    )
  }

  return(output)
}
.print.prior.weightfunction <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  ### prepare prior name
  # add prefix
  if(plot){
    out_prefix <- bquote(omega)
  }else{
    out_prefix <- "omega"
  }

  # type of steps
  if(short_name){
    steps_name <- switch(
      x[["side"]],
      "two-sided" = "2s: ",
      "one-sided" = "1s: "
    )
  }else{
    steps_name <- switch(
      x[["side"]],
      "two-sided" = "two-sided: ",
      "one-sided" = "one-sided: "
    )
  }

  # add steps
  out_steps  <- paste(trimws(x$steps, which = "left", whitespace = "0"), collapse = ", ")

  # distribution
  if(x$weights$type == "cumulative"){

    out_parameters <- paste(round(x$weights[["alpha"]], digits_estimates), collapse = ", ")
    if(parameter_names){
      out_parameters <- paste0("alpha = ", out_parameters)
    }
    if(short_name){
      out_distribution <- paste0("CumD")
    }else{
      out_distribution <- paste0("CumDirichlet")
    }

    if(!plot){
      output <- paste0(out_prefix, "[", steps_name, out_steps, "]", " ~ ", out_distribution, "(", out_parameters, ")")
    }else{
      output <- bquote(italic(.(out_prefix))[.(steps_name)*.(out_steps)]~"~"~italic(.(out_distribution))*(.(out_parameters)))
    }

  }else if(x$weights$type == "fixed"){

    out_parameters <- paste0(round(x$weights[["omega"]], digits_estimates), collapse = ", ")

    if(!plot){
      output <- paste0(out_prefix, "[", steps_name, out_steps, "]", " = ", "(", out_parameters, ")")
    }else{
      output <- bquote(italic(.(out_prefix))[.(steps_name)*.(out_steps)]~"="~(.(out_parameters)))
    }

  }else if(x$weights$type == "independent"){

    out_distribution <- if(x$weights$scale == "omega") "Independent" else "IndependentLog"
    out_parameters <- print(x$weights$prior, short_name = short_name, parameter_names = parameter_names,
                            plot = FALSE, digits_estimates = digits_estimates, silent = TRUE)

    if(!plot){
      output <- paste0(out_prefix, "[", steps_name, out_steps, "]", " ~ ", out_distribution, "(", out_parameters, ")")
    }else{
      output <- bquote(italic(.(out_prefix))[.(steps_name)*.(out_steps)]~"~"~italic(.(out_distribution))*(.(out_parameters)))
    }
  }

  return(output)
}
# 'Jeffreys(location)' and 'Jeffreys(scale)'; the short name is the same
.print.prior.improper       <- function(x, plot){

  output <- .bt_improper_format(x)
  if(plot){
    output <- bquote(italic(.(output)))
  }

  return(output)
}

#' @rdname print.prior
#' @return \code{format()} of an improper prior ([prior_jeffreys()]) returns
#'   its printed label, \code{"Jeffreys(location)"} or \code{"Jeffreys(scale)"}.
#' @export
format.prior.improper <- function(x, ...){

  .bt_improper_format(x)
}
.print.prior.none           <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  ### prepare prior name
  out_name <- "None"


  ### combine the results together
  if(!plot){
    output <- out_name
  }else{
    output <- bquote(italic(.(out_name)))
  }

  return(output)
}
.print.prior.phacking       <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  report_parameter <- .phacking_report_parameter(x)
  out_prefix <- if(plot) as.name(report_parameter) else report_parameter
  form_name <- if(short_name) substr(x$form, 1, 1) else x$form
  alpha_prior <- print(x$alpha, short_name = short_name, parameter_names = parameter_names,
                       plot = FALSE, digits_estimates = digits_estimates, silent = TRUE)
  format_p <- function(value) format(value, scientific = FALSE, digits = max(digits_estimates, 2), trim = TRUE)
  out_parameters <- paste0(
    "target = ", format_p(x$target), ", ",
    "source = ", format_p(x$source), ", ",
    "destination = ", format_p(x$destination), ", ",
    "form = ", form_name
  )

  if(!plot){
    if(report_parameter == "alpha"){
      output <- paste0(out_prefix, "[phacking: ", out_parameters, "] ~ ", alpha_prior)
    }else{
      output <- paste0(out_prefix, "[phacking: ", out_parameters, "] derived from alpha ~ ", alpha_prior)
    }
  }else{
    if(report_parameter == "alpha"){
      output <- bquote(italic(.(out_prefix))[.(out_parameters)]~"~"~.(alpha_prior))
    }else{
      output <- bquote(italic(.(out_prefix))[.(out_parameters)]~" derived from "~alpha~"~"~.(alpha_prior))
    }
  }

  return(output)
}
.print.prior.bias           <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  parts <- character()
  if(!is.null(x$selection)){
    parts <- c(parts, print(x$selection, short_name = short_name, parameter_names = parameter_names,
                            plot = FALSE, digits_estimates = digits_estimates, silent = TRUE))
  }
  if(!is.null(x$phacking)){
    parts <- c(parts, print(x$phacking, short_name = short_name, parameter_names = parameter_names,
                            plot = FALSE, digits_estimates = digits_estimates, silent = TRUE))
  }

  if(!plot){
    output <- paste(parts, collapse = " * ")
  }else{
    output <- bquote(.(paste(parts, collapse = " * ")))
  }

  return(output)
}
.print.prior.spike_and_slab <- function(x, short_name, parameter_names, plot, digits_estimates, silent){

  variable  <- print(.get_spike_and_slab_variable(x),  short_name, parameter_names, plot, digits_estimates, silent = TRUE)
  inclusion <- print(.get_spike_and_slab_inclusion(x), short_name, parameter_names, plot, digits_estimates, silent = TRUE)

  ### combine the results together
  if(!plot){
    output <- paste0(variable, " * ", inclusion)
    info <- .bt_fi_info(x)
    if(!is.null(info)){
      output <- paste0(output, " (", info$joint$ordinary[[info$term]]$owner, ", dilution ",
                       format(info$joint$omega), ", inclusion probability ",
                       if(is.na(info$prob)) "unavailable" else format(round(info$prob, digits_estimates)), ")")
    }
  }else{
    output <- bquote(.(variable) ~ "*" ~ .(inclusion))
  }

  return(output)
}
.print.prior.mixture        <- function(x, short_name, parameter_names, plot, digits_estimates, silent, inline){

  prior_names <- lapply(x, function(p){
    print(p,  short_name, parameter_names, plot, digits_estimates, silent = TRUE)
  })

  prior_weights <- attr(x, "prior_weights")
  prior_weights <- paste0("(", round(prior_weights, digits_estimates), "/", round(sum(prior_weights), digits_estimates), ")")
  info <- .bt_fi_info(x)
  if(isTRUE(is.na(info$prob))) prior_weights <- rep("(unavailable)", length(x))

  prior_components <- attr(x, "components")
  if(all(prior_components %in% c("null", "alternative"))){
    prior_order      <- order(prior_components)
    prior_names      <- prior_names[prior_order]
    prior_weights    <- prior_weights[prior_order]
    prior_components <- prior_components[prior_order]
  }

  if(!plot){

    output <- NULL

    # inline printing for summary tables
    if(inline){
      output <- paste0(paste0(prior_weights, " * ", prior_names), collapse = " + ")
    }else{
      for(component in unique(prior_components)){
        output <- paste0(output, component, ":\n")
        for(i in seq_along(prior_components)[prior_components == component]){
          output <- paste0(output, "  ", prior_weights[i], " * ", prior_names[[i]], "\n")
        }
      }
    }

    if(!is.null(info)){
      output <- paste0(output, " (dilution ", format(info$joint$omega), ", presence probability ",
                       if(is.na(info$prob)) "unavailable" else format(round(info$prob, digits_estimates)), ")")
    }
  }else{
    output <- Map(function(weight, prior) bquote(.(as.name(weight))~"*"~.(prior)), prior_weights, prior_names)
    output <- Reduce(function(x, y) bquote(.(x)~+~.(y)), output)
  }

  return(output)
}
