#' @title A shared g prior for continuous formula terms
#'
#' @description Supply one named entry of the formula prior list to
#' [JAGS_formula()] or [JAGS_fit()]. The entry owns a group of continuous
#' coefficients whose joint prior depends on their fitted design. By default
#' this is the regression Zellner--Siow prior used by \pkg{BayesFactor}.
#'
#' @param terms optional character vector of non-intercept term labels.
#' By default the group takes the remaining terms without a prior of their
#' own. Each must have one continuous column. Give factors separate priors
#' or a \code{__default_factor} prior.
#' @param g a strictly positive scalar prior, a positive point prior for a
#' fixed value, or \code{prior_hyper_g(a)}. The default is inverse gamma
#' with shape \eqn{1/2} and scale \eqn{r^2/2}, \eqn{r = \sqrt{2}/4}.
#' @param inclusion optional selection of terms as in [prior_R2()]. A point
#' prior declares a common inclusion probability, a Beta prior a shared
#' random inclusion probability. A named list declares independent gates for
#' the named terms only. Each probability must be strictly between zero and one.
#' @param sigma name of the residual SD in the model or a positive number
#' for a fixed multiplier, e.g. \code{1} for coefficients in predictor units.
#' A choice for a non-Gaussian model need not give the BayesFactor prior.
#' @param weights observation weights are currently unavailable. Omit this
#' argument for the unweighted Gram matrix.
#' @param a shape parameter greater than 2 of the hyper-g prior of
#' \insertCite{Liang2008;textual}{BayesTools}, equation 16.
#'
#' @details For \eqn{n} rows and centred design columns \eqn{X} of the
#' owned terms, write \eqn{G = X' X/n}. In the model with active set
#' \eqn{S}, the coefficients in units of \code{sigma} have the law
#' \eqn{N(0, g G_{SS}^{-1})}. Excluded coefficients are zero. With
#' \eqn{D} the diagonal matrix of indicators, JAGS samples a normal vector
#' \eqn{u} of precision \eqn{(D G D + I - D) / g} and uses \eqn{D u}. The
#' closed coordinates integrate to one. The Gram matrix is formed after
#' any predictor standardization, with the column means removed for the
#' prior only. Use centred predictors when the intercept prior is to
#' apply at the mean. Choose an intercept and a residual SD prior separately.
#'
#' \code{prior_hyper_g(a)} uses the conventional Zellner parameter
#' \eqn{g_Z = n g}, which multiplies \eqn{(X' X)^{-1}}. Its shrinkage
#' \eqn{g_Z/(1 + g_Z)} has the \eqn{Beta(1, a/2 - 1)} law. A Beta
#' prior passed directly to \code{g} instead puts that law on \eqn{g}.
#'
#' The catalog reports the coefficients in units of \code{sigma}, or
#' with that multiplier applied if requested through [parameter_catalog()].
#' The group scale is labelled \code{JZS{g}} for a group named \code{JZS}.
#' Without gates, [JAGS_bridgesampling()] uses the joint conditional normal
#' density and one prior for \eqn{g}. An inverse gamma prior of shape
#' \eqn{a} and scale \eqn{b} gives an ungated coefficient a Student t law
#' with \eqn{2a} degrees of freedom and scale
#' \eqn{\sqrt{(b/a) (G^{-1})_{jj}}} in units of \code{sigma}.
#'
#' A non-positive-definite Gram matrix, an invalid prior or invalid term
#' ownership stops with \code{BayesTools_g_invalid}. Random effects,
#' observation weights, dilution of shared g gates, bridge sampling with gates, and coefficient prior
#' densities for a group with gates are unavailable
#' (\code{BayesTools_g_unavailable}). Both conditions inherit
#' \code{BayesTools_g_condition}. There is no fixed group size limit.
#' Each gate affects a dense precision matrix. For large groups use the
#' single-threaded JAGS default.
#'
#' @return \code{prior_g()} returns a formula group declaration. The name
#' of its entry in the formula prior list names the group.
#' \code{prior_hyper_g()} returns a declaration for the \code{g} argument.
#'
#' @references \insertAllCited{}
#' @examples
#' priors <- list(intercept = prior("normal", list(0, 5)), JZS = prior_g())
#' JAGS_formula(~ complaints + learning, "mu", attitude, priors)
#' prior_g(g = prior("point", list(1)))
#' prior_g(g = prior_hyper_g(3), inclusion = prior("beta", list(1, 1)))
#' @export
prior_g <- function(terms = NULL, g = prior("invgamma", list(1/2, (sqrt(2)/4)^2 / 2)),
                    inclusion = NULL, sigma = "sigma", weights){

  if(!missing(weights) && !is.null(weights)){
    .bt_g_unavailable("Observation weights are unavailable for 'prior_g()'. Use an unweighted model or a weighted R-squared budget.")
  }
  if(!is.null(terms)){
    if(!is.character(terms) || !length(terms) || anyNA(terms) || any(!nzchar(trimws(terms))) ||
       anyDuplicated(.bt_R2_term_key(terms)) || "intercept" %in% trimws(terms)){
      .bt_g_stop("'terms' must name distinct non-intercept terms of the formula.")
    }
    terms <- unname(trimws(terms))
  }
  if(inherits(g, "BayesTools_hyper_g")){
    g <- prior_hyper_g(g$a)
  }else{
    if(!is.prior.simple(g) || is.prior.factor(g) || is.prior.mixture(g) || is.prior.discrete(g) ||
       is.prior.regularized_term(g) || is.prior.R2(g) || .is_prior_expression(g) ||
       is.prior.PET(g) || is.prior.PEESE(g) || !is.null(attr(g, "multiply_by", exact = TRUE))){
      .bt_g_stop("'g' must be a positive continuous scalar prior, a positive point prior or 'prior_hyper_g(a)'.")
    }
    .bt_g_validate(.validate_strictly_positive_prior(g, "g"))
  }
  .bt_g_validate(.bt_R2_check_inclusion(inclusion, terms))
  if(is.character(sigma)){
    .bt_g_validate(check_char(sigma, "sigma", allow_NA = FALSE))
    .bt_g_validate(.bt_check_jags_node_name(sigma, "sigma"))
  }else if(!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0){
    .bt_g_stop("'sigma' must be the name of the residual SD or a finite positive number.")
  }
  structure(list(terms = terms, g = g, inclusion = inclusion, sigma = unname(sigma)),
            class = "BayesTools_g")
}

#' @rdname prior_g
#' @export
prior_hyper_g <- function(a){

  if(!is.numeric(a) || length(a) != 1L || !is.finite(a) || a <= 2){
    .bt_g_stop("'a' must be a finite number greater than 2 for a proper hyper-g prior.")
  }
  structure(list(a = unname(a)), class = "BayesTools_hyper_g")
}

#' @export
print.BayesTools_g <- function(x, ...){

  cat("Shared g prior on ", if(is.null(x$terms)) "remaining continuous terms" else paste(x$terms, collapse = ", "),
      ", in units of ", x$sigma, if(!is.null(x$inclusion)) ", with inclusion gates", "\n", sep = "")
  if(inherits(x$g, "BayesTools_hyper_g")){
    cat("  Hyper-g (a = ", x$g$a, ")\n", sep = "")
  }else{
    print(x$g)
  }
  invisible(x)
}

.bt_g_stop <- function(message, class = "BayesTools_g_invalid"){
  stop(structure(list(message = message, call = NULL),
                 class = c(class, "BayesTools_g_condition", "error", "condition")))
}

.bt_g_unavailable <- function(message){
  .bt_g_stop(message, "BayesTools_g_unavailable")
}

.bt_g_validate <- function(expr){
  tryCatch(expr, error = function(e) .bt_g_stop(conditionMessage(e)))
}
