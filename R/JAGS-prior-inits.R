#' @title Create initial values for 'JAGS' model
#'
#' @description Creates initial values for priors in
#' a 'JAGS' model. Every component of a \code{\link{prior_mixture}} is
#' initialized, and each chain starts in a component drawn from the mixture's
#' prior weights, including publication-bias mixtures with selection or
#' p-hacking components.
#'
#' @param chains number of chains
#' @param seed seed for random number generation: a number between
#'   \code{-.Machine$integer.max} and \code{.Machine$integer.max}. The initial values are drawn
#'   after \code{set.seed(seed)}; each chain's \code{.RNG.seed} is drawn from the
#'   same seed with \code{sample.int(.Machine$integer.max, chains)}, so the seed
#'   of a chain does not depend on the number of chains. The caller's
#'   random-number state (\code{.Random.seed} and \code{RNGkind()}) is restored
#'   afterwards. With \code{seed = NULL}, the seed is first drawn from the
#'   caller's random-number stream with \code{sample(666666, 1)}, which
#'   advances that stream by this one draw.
#'
#' @inheritParams JAGS_add_priors
#'
#' @return \code{JAGS_get_inits} returns a list with one element per chain,
#' containing the chain's JAGS initial values and its \code{.RNG.name} and
#' \code{.RNG.seed}. The generator is \code{"base::Super-Duper"} for up to
#' four chains and \code{"lecuyer::RngStream"} for more chains, so the streams
#' of a fit change when it is run with more than four chains. With an empty \code{prior_list}, each element contains
#' only \code{.RNG.name} and \code{.RNG.seed}, so that fits of models whose
#' priors are specified only in the model syntax remain reproducible.
#'
#' @details A prior can declare the region its initial values are drawn from
#' with the attribute \code{init_range}: \code{attr(prior, "init_range") <-
#' c(lower, upper)}, two non-missing numbers with \code{lower <= upper}, either
#' of them infinite (no restriction on that side), on the scale of the
#' parameter of the prior (a \code{multiply_by} attribute does not enter). The
#' initial value of each chain is then a draw from the prior restricted to the
#' range: a uniform between the prior probabilities of the two bounds, mapped
#' through the prior's quantile function. The value is always inside the range
#' and follows the restricted prior to the resolution of that quantile
#' function; in a range narrower than this resolution (a few representable
#' numbers wide, or far in a tail), chains can start at the same value. Equal
#' bounds fix the start at that value. The prior, the model and its posterior
#' are unchanged.
#'
#' The attribute applies where a continuous prior, truncated or not, is
#' initialized as one scalar node: an entry of \code{prior_list}, a continuous
#' formula coefficient (also with a fixed-scale ridge or lasso prior assigned
#' to it), a random-effect SD that is one node (of an uncorrelated, correlated
#' or \code{cs()}, \code{ar1()} or \code{car()} block, a gated SD, the SD of a
#' variance allocation), and the components of a spike-and-slab prior (the slab
#' and the inclusion prior) or a mixture prior. The other regularized priors
#' refuse it: a horseshoe prior, a ridge or lasso prior with an estimated
#' scale or with \code{terms}, and one on a factor term or supplying the
#' priors of a group of terms.
#'
#' On a factor prior ([prior_factor()] with treatment, independent,
#' orthonormal or mean-difference contrasts, also as the slab or a component),
#' the range applies to every coordinate of the node of the term: the
#' coefficient of each level of treatment and independent contrasts, and each
#' of the \code{K - 1} coordinates of orthonormal and mean-difference
#' contrasts (not the level effects derived from them). Coordinates with
#' independent laws (treatment and independent contrasts, and the
#' multivariate normal) are each drawn as a scalar prior is. The coordinates
#' of a multivariate t or Cauchy prior are drawn in order, each from its
#' conditional law given the earlier coordinates, a t with \code{df + j - 1}
#' degrees of freedom and scale
#' \code{scale * sqrt((df + sum of the earlier squares / scale^2) / (df + j - 1))},
#' restricted to the range; such a start is a point of the range with
#' positive prior density, not a draw of the joint prior restricted to the
#' range, and the scale-mixture node of the prior starts at 1. The range
#' applies to the initial values handed to JAGS: JAGS' own initialization of
#' the node of a multivariate normal prior can move a coordinate by a rounding
#' error (a start of \code{0.1} can become \code{0.10000000000000009}). The
#' factor-indexed SDs of \code{hcs()} and \code{har()} blocks are an
#' independent factor prior built from the block's SD prior: each starts in
#' the range of that prior.
#'
#' On the Beta prior given as the \code{total} of [prior_R2()] (the slab of a
#' spike-and-slab total), the range restricts the start of the budget's total
#' R-squared \eqn{r} in the model: its node is the total itself, or
#' \code{<parameter>_<name>_variable} for a budget with inclusion gates, a
#' spike-and-slab total or terms that the formula lacks under
#' \code{gate_action = "remove"}. The start is drawn from the Beta law of
#' \eqn{r} with every gate open (as without the attribute: the declared Beta
#' prior, or the shapes that the \code{convention} of [R2_model()] derives
#' from it), restricted to the range; a fixed start of one is refused, since
#' the total R-squared must start below one. Under
#' \code{gate_action = "redistribute"}, a budget none of whose terms the
#' formula has is not part of the model, and its range is not used.
#' With a spike-and-slab total, the budget starts with its slab selected and
#' its inclusion probability is drawn as without the attribute. Under the
#' \code{"linked"} convention, a budget with gates or a spike-and-slab total
#' derives \eqn{r} from its allocation and refuses the attribute. The other
#' priors of a budget (the allocation, the \code{fixed_share} of
#' [R2_random()], the inclusion priors of the gates and of a spike-and-slab
#' total, the spike) and a \code{total} that is a [parameter_source()] (whose
#' prior in \code{prior_list} declares the start of its parameter) refuse it.
#'
#' A malformed declaration (not a numeric vector of two non-missing values
#' with \code{lower <= upper}), a range that does not meet the prior's support,
#' a range whose prior probability is zero or cannot be represented in double
#' precision or whose quantiles at the probabilities 0.005, 0.5 and 0.995 of
#' the range are not finite values with a finite log density of the prior
#' (checked before any random number is drawn, so whatever the seed; the
#' location of a moment or inverse-moment prior, where its density is zero,
#' passes as a point inside the range, such as the quantile at 0.5 of a
#' symmetric range; for a factor prior, the law of one coordinate), and the
#' attribute on any other prior (point, also point factor, discrete, vector,
#' ordered, R-squared other than the total of a budget, regularized,
#' publication-bias, correlation and expression priors
#' and the components of a correlation mixture, allocation weights, a
#' spike-and-slab or mixture prior itself, an unused default prior of a
#' formula, and the random-effect specifications and known group covariances
#' of a formula) stop with an error of class
#' \code{BayesTools_init_range_invalid}, which inherits
#' \code{BayesTools_prior_input}, with the fields \code{parameter},
#' \code{component}, \code{reason} (\code{"malformed"}, \code{"support"},
#' \code{"probability"} or \code{"scope"}) and \code{init_range}. The check
#' before drawing covers the bulk of the range: a start drawn in its extreme
#' tails that is not a usable value of the prior (one that rounds onto a pole
#' of the density, or overflows), or exactly at the location of a moment or
#' inverse-moment prior, is refused with the reason \code{"probability"} when
#' it is drawn, and another seed or a narrower range avoids it. Without
#' the attribute, the initial values and the random numbers drawn for them
#' are unchanged.
#'
#' @examples
#' # start the residual SD between 0.9 and 1.1 outcome SDs (here 2.1)
#' sigma <- prior("invgamma", list(shape = 0.01, scale = 0.01 * 2.1))
#' attr(sigma, "init_range") <- c(0.9, 1.1) * 2.1
#' JAGS_get_inits(list(sigma = sigma), chains = 2, seed = 1)
#'
#' @export
JAGS_get_inits            <- function(prior_list, chains, seed){

  .JAGS_check_inits_input(prior_list, chains, seed)

  # select seed at random if none was specified
  if(is.null(seed)){
    seed <- sample(666666, 1)
  }
  rng_state <- .bt_rng_state()
  on.exit(.bt_rng_restore(rng_state), add = TRUE)

  .JAGS_seeded_inits(prior_list, chains, seed)
}

.JAGS_check_inits_input    <- function(prior_list, chains, seed){

  check_int(chains, "chains", lower = 1)
  check_real(seed, "seed", lower = -.Machine$integer.max, upper = .Machine$integer.max,
             allow_NULL = TRUE, allow_NA = FALSE)

  # without priors, only the random-number generator is initialized
  if(length(prior_list) > 0){
    check_list(prior_list, "prior_list")
    if(is.prior(prior_list) | !all(sapply(prior_list, is.prior)))
      stop("'prior_list' must be a list of priors.")
    .check_prior_list_unique_names(prior_list)
    .bt_check_improper_prior_list(prior_list)
    .bt_validate_ordered_shared_allocations(prior_list)
    .JAGS_check_init_ranges(prior_list)
  }

  invisible(TRUE)
}

# Initial values of JAGS_fit(). A seeded fit draws them inside its own
# random-number scope, so its state sequence is that of 'set.seed(seed)'; an
# unseeded fit takes one seed from the caller's stream and restores the
# caller's state afterwards, as JAGS_get_inits() does. 'spread_starts' as in
# .JAGS_seeded_inits() (FALSE on a restart of JAGS_fit()).
.JAGS_fit_inits            <- function(prior_list, chains, seed, spread_starts = TRUE){

  .JAGS_check_inits_input(prior_list, chains, seed)
  if(is.null(seed)){
    seed <- sample(666666, 1)
    rng_state <- .bt_rng_state()
    on.exit(.bt_rng_restore(rng_state), add = TRUE)
  }
  .JAGS_seeded_inits(prior_list, chains, seed, spread_starts)
}

# Initial values and chain seeds of 'seed', drawn in the current random-number
# stream: callers scope it (JAGS_get_inits() for itself, JAGS_fit() for the
# whole fit), so that the caller's state is restored afterwards. With
# 'spread_starts = FALSE' every chain takes the starting configuration of
# chain 1 (the first maximal row of a diluted R-squared budget,
# .bt_R2_core_inits()); the random numbers drawn are the same.
.JAGS_seeded_inits         <- function(prior_list, chains, seed, spread_starts = TRUE){

  has_priors  <- length(prior_list) > 0
  chain_seeds <- .JAGS_chain_seeds(seed, chains)

  # reset the seed so that the initial values do not depend on the chain seeds
  set.seed(seed)

  # create the starting values
  inits <- vector("list", chains)
  for(j in 1:chains){

    temp_inits <- if(has_priors) .JAGS_get_inits.fun(prior_list, chain = if(spread_starts) j else 1L) else list()

    temp_inits[[".RNG.seed"]] <- chain_seeds[[j]]
    temp_inits[[".RNG.name"]] <- if(chains > 4) "lecuyer::RngStream" else "base::Super-Duper"

    inits[[j]] <- temp_inits
  }

  return(inits)
}

# Caller random-number state -------------------------------------------------
#
# Seeded public functions leave the caller's random-number generator exactly
# as they found it: '.Random.seed', or its absence, and all three RNGkind()
# components. They seed under the caller's kind, so the values drawn inside
# the scope do not change. Without a caller '.Random.seed', the kind is reset
# explicitly, because R keeps the kind set inside the scope when
# '.Random.seed' is removed.
.bt_rng_state              <- function(){

  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  list(
    has_seed = has_seed,
    seed = if(has_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE),
    kind = RNGkind()
  )
}

.bt_rng_restore            <- function(state){

  if(isTRUE(state$has_seed)){
    assign(".Random.seed", state$seed, envir = globalenv())
    return(invisible(NULL))
  }
  if(!identical(RNGkind(), state$kind)){
    # Restoring the caller's own sample kind repeats R's warning about the
    # 'Rounding' sampler, which the caller already received.
    suppressWarnings(RNGkind(
      kind = state$kind[[1L]],
      normal.kind = state$kind[[2L]],
      sample.kind = state$kind[[3L]]
    ))
  }
  if(exists(".Random.seed", envir = globalenv(), inherits = FALSE)){
    rm(".Random.seed", envir = globalenv())
  }

  invisible(NULL)
}

# Derives the per-chain JAGS '.RNG.seed' values from the user seed through R's
# RNG (and leaves R's RNG state advanced from 'set.seed(seed)', inside the
# caller's scope). Sampling without replacement keeps the chains' seeds
# distinct and prefix-stable: chain k's seed does not depend on the number of
# chains. Unlike 'seed + chain', chain k + 1 of seed s does not reuse the
# stream of chain k of seed s + 1.
.JAGS_chain_seeds          <- function(seed, chains){

  set.seed(seed)
  sample.int(.Machine$integer.max, chains)
}

# Derives the user seeds of automatic restarts ('JAGS_fit()' attempts 2, 3, ...)
# from the user seed through R's RNG, in a stream distinct from the chain seeds:
# the first L'Ecuyer-CMRG substream after 'set.seed(seed, kind = "L'Ecuyer-CMRG")'.
# Sampling without replacement keeps restart i's seed independent of the number
# of restarts. Unlike 'seed + i', restart i of seed s does not reproduce the
# first attempt of seed s + i. The caller's RNG kind and state are restored.
.JAGS_restart_seeds        <- function(seed, restarts){

  rng_state <- .bt_rng_state()
  on.exit(.bt_rng_restore(rng_state), add = TRUE)

  set.seed(seed, kind = "L'Ecuyer-CMRG")
  assign(
    ".Random.seed",
    parallel::nextRNGStream(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)),
    envir = .GlobalEnv
  )
  sample.int(.Machine$integer.max, restarts)
}

# (the chain index 'chain' places the gates of a diluted R-squared budget,
# .bt_R2_core_inits())
.JAGS_get_inits.fun        <- function(prior_list, chain = 1L){

  temp_inits <- list()
  ordered_allocation_keys <- character()

  for(i in seq_along(prior_list)){

    if(!is.null(attr(prior_list[[i]], "g_term", exact = TRUE))){
      # The conditional normal vector starts at its zero mean in JAGS.
      next
    }else if(.bt_g_reciprocal(prior_list[[i]])){
      value <- .JAGS_init.simple(prior_list[[i]], names(prior_list)[i])[[1L]]
      temp_inits[[paste0("prior_par_inv_", names(prior_list)[i])]] <- 1 / value
    }else if(identical(prior_list[[i]][["distribution"]], "hyper_g")){
      next
    }else if(is.prior.regularized_term(prior_list[[i]])){
      # Positive scales are initialized from their declared priors; JAGS can
      # initialize the centred, zero-location coefficient at its typical value.
      temp_inits <- c(temp_inits, .JAGS_get_inits.fun(.bt_regularized_primitives(prior_list[[i]])))
    }else if(is.prior.point(prior_list[[i]])){

      next

    }else if(is.prior.weightfunction(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.weightfunction(prior_list[[i]]))

    }else if(is_prior_phacking(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.phacking(prior_list[[i]]))

    }else if(is_prior_bias(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.bias(prior_list[[i]]))

    }else if(is.prior.PET(prior_list[[i]]) | is.prior.PEESE(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.PP(prior_list[[i]]))

    }else if(is.prior.R2(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.R2(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.R2_budget(prior_list[[i]])){

      temp_inits <- c(temp_inits, .bt_R2_core_inits(prior_list[[i]], chain))

    }else if(is.prior.spike_and_slab(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.spike_and_slab(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.mixture(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.mixture(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.ordered(prior_list[[i]])){

      ordered_inits <- .JAGS_init.ordered(
        prior_list[[i]],
        names(prior_list)[i],
        emitted_allocations = ordered_allocation_keys
      )
      temp_inits <- c(temp_inits, ordered_inits[["inits"]])
      ordered_allocation_keys <- unique(c(
        ordered_allocation_keys,
        ordered_inits[["allocation_keys"]]
      ))

    }else if(is.prior.factor(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.factor(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.vector(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.vector(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.simple(prior_list[[i]])){

      temp_inits <- c(temp_inits, .JAGS_init.simple(prior_list[[i]], names(prior_list)[i]))

    }else if(is.prior.improper(prior_list[[i]])){

      temp_inits[[names(prior_list)[i]]] <- .JAGS_init_range_improper_draw(prior_list[[i]], names(prior_list)[i])

    }
  }

  .bt_fi_initial(prior_list, temp_inits, chain)
}
.JAGS_init.simple          <- function(prior, parameter_name){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.simple(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  # no initialization for expression priors: require higher-level input
  if(.is_prior_expression(prior)){
    return()
  }

  if(prior[["distribution"]] == "point"){

    return()

  }else{
    init <- list()

    init[[parameter_name]] <- if(is.null(attr(prior, "init_range", exact = TRUE))){
      .prior_numerical_finite(rng(prior, 1), prior$distribution, operation = "initialization")
    }else{
      .JAGS_init_range_draw(prior, parameter_name)
    }
    if(prior$distribution %in% c("moment", "invmoment")){
      value <- init[[parameter_name]]
      log_density <- tryCatch(.prior_simple_lpdf_evaluator(prior)(value),
        BayesTools_numerical_condition = function(condition) condition)
      if(inherits(log_density, "BayesTools_numerical_condition")){
        condition <- .prior_numerical_condition("initialization", prior$distribution, "log", seq_along(value),
          if(inherits(log_density, "BayesTools_numerical_range_limit")){
            "This consumer requires finite usable normalized log density; inspect the declared numerical limit and the numerical condition"
          }else "The declared normalized log density could not be resolved at supported precision", error = TRUE,
          range = inherits(log_density, "BayesTools_numerical_range_limit"))
        condition$values <- value
        condition$log_density <- log_density$log_density
        condition$parent <- log_density
        stop(condition)
      }
      failed <- which(value == prior$parameters$location | !is.finite(log_density))
      if(length(failed)){
        condition <- .prior_numerical_condition("initialization", prior$distribution,
          "log", failed, "This consumer requires finite usable normalized log density", error = TRUE)
        condition$values <- value[failed]
        condition$log_density <- log_density[failed]
        stop(condition)
      }
    }
  }

  return(init)
}
.JAGS_positive_gamma_initialization <- function(shape, label){

  shape <- as.numeric(shape)
  if(length(shape) == 0L || any(!is.finite(shape)) || any(shape <= 0)){
    stop("Gamma initialization shapes must be finite and positive.",
         call. = FALSE)
  }

  values <- stats::rgamma(length(shape), shape = shape, rate = 1)
  invalid <- !is.finite(values) | values <= 0
  if(!any(invalid)){
    return(values)
  }

  .JAGS_initialization_median_warning(label)
  medians <- stats::qgamma(0.5, shape = shape, rate = 1)
  if(all(medians == 0) && length(unique(shape)) == 1L){
    # Equal shapes have equal medians. Their common magnitude is immaterial to
    # the normalized simplex, so an order-one vector represents the exact
    # median proportions even when the common median underflows.
    medians[] <- 1
  }
  if(any(!is.finite(medians)) || any(medians <= 0)){
    stop(
      "RNG initialization failed for ", label,
      ", and the distribution medians are not representable as strictly ",
      "positive finite values.",
      call. = FALSE
    )
  }
  medians <- medians / max(medians)
  if(any(!is.finite(medians)) || any(medians <= 0)){
    stop(
      "The median fallback for ", label,
      " could not be rescaled to a strictly positive interior state.",
      call. = FALSE
    )
  }

  medians
}
.JAGS_binary_cumulative_initialization <- function(alpha, label){

  alpha <- as.numeric(alpha)
  if(length(alpha) != 2L || any(!is.finite(alpha)) || any(alpha <= 0)){
    stop("Gamma initialization shapes must be finite and positive.",
         call. = FALSE)
  }

  # the ratio of the two Gamma draws is the Beta(alpha[2], alpha[1]) weight of
  # the 'omega_ratio' node
  eta <- stats::rgamma(2L, shape = alpha, rate = 1)
  omega_ratio <- NA_real_
  if(all(is.finite(eta)) && all(eta > 0)){
    eta <- eta / max(eta)
    omega_ratio <- eta[2L] / sum(eta)
  }
  if(is.finite(omega_ratio) && omega_ratio > 0 && omega_ratio < 1){
    return(omega_ratio)
  }

  # The pair underflowed or rounds the ratio to the boundary, which JAGS does
  # not need to be refused: start at the median of the weight, as the
  # initialization of more than two bins starts at the medians. Only a median
  # that is not an interior value at the precision qbeta() reaches (a warning
  # of qbeta() is that limit) is a representability limit and stops.
  .JAGS_initialization_median_warning(label)
  omega_ratio <- tryCatch(
    stats::qbeta(0.5, alpha[2L], alpha[1L]),
    warning = function(w) NA_real_
  )
  if(!is.finite(omega_ratio) || omega_ratio <= 0 || omega_ratio >= 1){
    stop(
      "The initialization for ", label,
      " is not representable as a finite interior cumulative weight.",
      call. = FALSE
    )
  }

  omega_ratio
}

.JAGS_initialization_median_warning <- function(label){

  warning(
    "RNG initialization failed for ", label,
    "; attempting a deterministic, order-one rescaling of the distribution medians.",
    call. = FALSE,
    immediate. = TRUE
  )
}
.JAGS_init.vector          <- function(prior, parameter_name){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.vector(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  # no initialization for expression priors: require higher-level input
  if(.is_prior_expression(prior)){
    return()
  }

  if(prior[["distribution"]] == "point"){

    return()

  }else{

    init <- list()


    if(prior[["distribution"]] == "dirichlet"){
      eta_init <- .JAGS_positive_gamma_initialization(
        shape = rep(
          prior$parameters[["alpha"]],
          length.out = prior$parameters[["K"]]
        ),
        label = paste0("Dirichlet prior '", parameter_name, "'")
      )
      init[[.JAGS_prior_dirichlet_eta_name(parameter_name)]] <- eta_init
    }else if(prior[["distribution"]] == "mt"){
      scale_mixture <- rng(prior("gamma", list(shape = prior$parameters[["df"]]/2, rate = prior$parameters[["df"]]/2)), 1)
      if(!is.finite(scale_mixture) || scale_mixture <= 0){
        .prior_numerical_signal("initialization", "mt", "finite", 1L,
          paste0("The scale-mixture draw Gamma(df / 2, df / 2) of the prior '", parameter_name,
                 "' is not a finite positive value for df = ", format(prior$parameters[["df"]], digits = 3),
                 "; use a larger 'df'"),
          error = TRUE)
      }
      init[[paste0("prior_par_s_", parameter_name)]] <- scale_mixture
      init[[paste0("prior_par_z_", parameter_name)]] <- rng(prior("mnormal", list(mean = 0, sd = prior$parameters[["scale"]], K = prior$parameters[["K"]])), 1)[1,]
    }else{
      init[[parameter_name]] <- rng(prior, 1)[1,]
    }

  }

  return(init)
}
.JAGS_init.factor          <- function(prior, parameter_name){

  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.factor(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")
  check_int(.get_prior_factor_levels(prior), "levels", lower = 1)

  # no initialization for expression priors: require higher-level input
  if(.is_prior_expression(prior)){
    return()
  }

  if(is.prior.ordered(prior)){

    init <- .JAGS_init.ordered(prior, parameter_name)[["inits"]]

  }else if(!is.null(attr(prior, "init_range", exact = TRUE))){

    # every coordinate of the node inside the declared range
    init <- .JAGS_init_range_factor(prior, parameter_name)

  }else if(is.prior.treatment(prior) | is.prior.independent(prior)){

    init <- list()
    init[[parameter_name]] <- rng(prior, .get_prior_factor_levels(prior))

  }else if(is.prior.orthonormal(prior) | is.prior.meandif(prior)){

    prior$parameters[["K"]] <- .get_prior_factor_levels(prior)

    # remove the orthonormal/meandif class, otherwise samples from the transformed distributions are generated
    class(prior) <- class(prior)[!class(prior) %in% c("prior.orthonormal", "prior.meandif")]

    init <- .JAGS_init.vector(prior, parameter_name)

  }

  return(init)
}
.JAGS_init.ordered         <- function(prior, parameter_name, emitted_allocations = character()){

  .bt_require_ordered_metadata(prior, parameter_name)
  .check_prior(prior, allow_expressions = TRUE)
  if(!is.prior.ordered(prior))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  metadata <- .prior_ordered_metadata(prior)
  total_name <- .prior_ordered_total_name(parameter_name)
  init <- .JAGS_init.ordered_total(prior$total, total_name, metadata$theta_dim)

  emitted_now <- character()
  for(record in .prior_ordered_dirichlet_records(prior)){
    if(record$key %in% emitted_allocations || record$key %in% emitted_now){
      next
    }
    eta_init <- .JAGS_positive_gamma_initialization(
      shape = rep(record$spec$alpha, length.out = record$dim),
      label = paste0("ordered allocation '", record$node, "'")
    )
    init[[.JAGS_prior_dirichlet_eta_name(record$node)]] <- eta_init
    emitted_now <- c(emitted_now, record$key)
  }

  list(inits = init, allocation_keys = emitted_now)
}

.JAGS_init.ordered_total   <- function(total, total_name, theta_dim){

  if(.is_prior_expression(total)){
    return(list())
  }

  if(is.prior.point(total)){
    return(list())
  }

  if(is.prior.spike_and_slab(total) && theta_dim > 1L){
    variable <- .get_spike_and_slab_variable(total)
    inclusion <- .get_spike_and_slab_inclusion(total)
    init <- list()
    # no initialization for expression priors: require higher-level input
    if(!is.prior.point(variable) && !.is_prior_expression(variable)){
      init[[paste0(total_name, "_variable")]] <- rng(variable, theta_dim)
    }
    if(!is.prior.point(inclusion) && !.is_prior_expression(inclusion)){
      init[[paste0(total_name, "_inclusion")]] <- rng(inclusion, 1)
    }
    return(init)
  }

  if(theta_dim > 1L){
    init <- list()
    init[[total_name]] <- rng(total, theta_dim)
    return(init)
  }

  total_list <- list(total)
  names(total_list) <- total_name
  .JAGS_get_inits.fun(total_list)
}
.JAGS_init.PP              <- function(prior){

  .check_prior(prior)
  if(!is.prior.PET(prior) & !is.prior.PEESE(prior))
    stop("improper prior provided")

  if(is.prior.PET(prior)){
    init <- .JAGS_init.simple(prior, "PET")
  }else if(is.prior.PEESE(prior)){
    init <- .JAGS_init.simple(prior, "PEESE")
  }

  return(init)
}
.JAGS_init.weightfunction  <- function(prior, component_id = NULL){

  .check_prior(prior)
  if(!is.prior.weightfunction(prior))
    stop("improper prior provided")

  if(is.null(component_id)){
    return(selection_backend_spec(prior)$init)
  }

  .selection_JAGS_init_weightfunction_component(prior, component_id)
}
.JAGS_init.phacking       <- function(prior){

  .check_prior(prior)
  if(!is_prior_phacking(prior))
    stop("improper prior provided")

  return(selection_backend_spec(prior)$init)
}
.JAGS_init.bias           <- function(prior){

  .check_prior(prior)
  if(!is_prior_bias(prior))
    stop("improper prior provided")

  return(selection_backend_spec(prior)$init)
}
.JAGS_init.spike_and_slab  <- function(prior, parameter_name){

  .check_prior(prior)
  if(!is.prior.spike_and_slab(prior))
    stop("improper prior provided")

  prior_variable        <- list(.get_spike_and_slab_variable(prior))
  names(prior_variable) <- paste0(parameter_name, "_variable")
  init <- .JAGS_get_inits.fun(prior_variable)

  inclusion <- .get_spike_and_slab_inclusion(prior)
  if(!is.prior.point(inclusion) && !.is_prior_expression(inclusion)){
    init[[paste0(parameter_name, "_inclusion")]] <- if(is.null(attr(inclusion, "init_range", exact = TRUE))){
      rng(inclusion, 1)
    }else{
      .JAGS_init_range_draw(inclusion, paste0(parameter_name, "_inclusion"))
    }
  }


  return(init)
}
.JAGS_init.mixture         <- function(prior_list, parameter_name){

  .check_prior_list(prior_list, allow_expressions = TRUE)
  if(!is.prior.mixture(prior_list))
    stop("improper prior provided")
  check_char(parameter_name, "parameter_name")

  if(inherits(prior_list, "prior.bias_mixture")){

    # dispatch between publication bias prior mixture and a standard prior mixture
    components        <- .JAGS_bias_mixture_components(prior_list)
    is_PET            <- components$PET
    is_PEESE          <- components$PEESE
    is_weightfunction <- components$weightfunction
    is_phacking       <- components$phacking
    is_bias           <- components$bias
    is_none           <- components$none
    branch_info       <- lapply(prior_list, .selection_branch_info)
    has_selection     <- vapply(branch_info, function(x) !is.null(x$selection), logical(1))
    has_phacking      <- vapply(branch_info, function(x) !is.null(x$phacking),  logical(1))

    init <- list()

    # if any prior is bias related, the whole component must be dispatching publication bias
    if(any(!(is_PET | is_PEESE | is_weightfunction | is_phacking | is_bias | is_none)))
      stop("Mixture of publication bias and standard priors is not supported.")

    if(any(is_PET)){
      if(sum(is_PET) > 1) stop("Only one PET style publication bias adjustment is allowed.")

      named_prior_PET <- prior_list[[which(is_PET)]]
      class(named_prior_PET) <- class(named_prior_PET)[!class(named_prior_PET) %in% "prior.PET"]
      named_prior_PET <- list("PET_1" = named_prior_PET)

      init <- c(init, .JAGS_get_inits.fun(named_prior_PET))
    }
    if(any(is_PEESE)){
      if(sum(is_PEESE) > 1) stop("Only one PEESE style publication bias adjustment is allowed.")

      named_prior_PEESE <- prior_list[[which(is_PEESE)]]
      class(named_prior_PEESE) <- class(named_prior_PEESE)[!class(named_prior_PEESE) %in% "prior.PEESE"]
      named_prior_PEESE <- list("PEESE_1" = named_prior_PEESE)

      init <- c(init, .JAGS_get_inits.fun(named_prior_PEESE))
    }
    if(any(has_selection) || any(has_phacking)){
      init <- c(init, selection_backend_spec(prior_list)$init)
    }else{
      init[["bias_indicator"]] <- rng(prior_list, 1, sample_components = TRUE)
    }

  }else{

    prior_components <- as.list(prior_list)
    class(prior_components) <- "list"
    names(prior_components) <- paste0(parameter_name, "_component_", seq_along(prior_components))

    init <- .JAGS_get_inits.fun(prior_components)
    init[[paste0(parameter_name, "_indicator")]] <- rng(prior_list, 1, sample_components = TRUE)

  }

  return(init)
}
