#' @title Shared methods for fitted models
#'
#' @description These S3 generics let modelling packages register methods
#' for their fitted objects. See the method for the model class for its
#' arguments and return value.
#'
#' @details
#' \code{summary_models()} summarizes the models in an ensemble.
#' \code{log_lik()} extracts log likelihoods and \code{marginal_means()}
#' computes marginal means. \code{plot_diagnostic()} plots diagnostics.
#' \code{add_marglik()}, \code{add_loo()} and \code{add_waic()} add marginal
#' likelihoods, leave-one-out estimates and WAIC to a fit, respectively.
#' \code{dffits()} measures the influence of observations on fitted values.
#' Its default method calls [stats::dffits()].
#'
#' @param object,x,model A fitted model or ensemble.
#' @param ... Additional arguments passed to the method.
#'
#' @return A model summary, log likelihoods, marginal means, a diagnostic
#' plot, an updated fit or influence measures, depending on the generic
#' and the model class.
#'
#' @seealso [interpret()], [plot_models()]
#' @name model_generics
NULL

# A named legacy first argument can leave the generic dispatching on
# positional samples. Preserve the old match unless the class supplies a
# method of its own, in which case that name belongs to the method.
.bt_legacy_ensemble_call <- function(generic, first, object, named, envir){

  named <- as.character(named)
  if(!any(nzchar(named) & startsWith(first, named))) return(FALSE)
  if(missing(object) || !is.object(object)) return(TRUE)
  !any(vapply(class(object), function(cls){
    !is.null(utils::getS3method(generic, cls, optional = TRUE, envir = envir))
  }, logical(1)))
}

#' @rdname model_generics
#' @export
summary_models <- function(object, ...){
  UseMethod("summary_models")
}

#' @rdname model_generics
#' @export
log_lik <- function(object, ...){
  UseMethod("log_lik")
}

#' @rdname model_generics
#' @export
marginal_means <- function(object, ...){
  UseMethod("marginal_means")
}

#' @rdname model_generics
#' @export
plot_diagnostic <- function(x, ...){
  UseMethod("plot_diagnostic")
}

#' @rdname model_generics
#' @export
add_marglik <- function(object, ...){
  UseMethod("add_marglik")
}

#' @rdname model_generics
#' @export
add_loo <- function(object, ...){
  UseMethod("add_loo")
}

#' @rdname model_generics
#' @export
add_waic <- function(object, ...){
  UseMethod("add_waic")
}

#' @rdname model_generics
#' @export
dffits <- function(model, ...){
  UseMethod("dffits")
}

#' @rdname model_generics
#' @export
dffits.default <- function(model, ...){
  stats::dffits(model, ...)
}
