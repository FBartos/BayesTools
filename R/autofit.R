# Convergence checks and automatic refitting. The package that declares a model
# selects the draws to check and words the warnings.
.time_units <- c(secs = 1, mins = 60, hours = 3600, days = 86400, weeks = 604800, years = 31557600)

.control_number <- function(x, name, lower = 0, null = TRUE) {
  if (is.null(x) && null) return(NULL)
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) || x < lower) {
    .engine_error(sprintf("'%s' must be one number of at least %s%s.", name, format(lower), if (null) ", or NULL" else ""), "control")
  }
  as.numeric(x)
}

.control_count <- function(x, name, minimum = 0L) {
  tryCatch(.engine_count(x, name, minimum), bt_engine_error = function(e) .engine_error(conditionMessage(e), "control"))
}

# See bt_check_convergence() for the meaning of the limits.
#' @rdname bt_autofit
#' @order 4
bt_convergence_checks <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL) {
  for (name in c("max_error", "max_SD_error")) {
    x <- .control_number(get(name), name)
    if (!is.null(x) && x == 0) .engine_error(sprintf("'%s' must be positive, or NULL.", name), "control")
  }
  if (!is.null(max_SD_error) && max_SD_error > 1) .engine_error("'max_SD_error' must be at most one.", "control")
  list(max_Rhat = .control_number(max_Rhat, "max_Rhat", 1), min_ESS = .control_number(min_ESS, "min_ESS"),
       max_error = .control_number(max_error, "max_error"), max_SD_error = .control_number(max_SD_error, "max_SD_error"))
}

# See bt_autofit() and bt_autoextend() for the stopping rules.
#' @rdname bt_autofit
#' @order 3
bt_autofit_control <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
                               max_time = list(time = 60, unit = "mins"), sample_extend = 1000, restarts = 10, max_extend = 10,
                               burnin_max_Rhat = NULL, burnin_extend = 500, burnin_max_extend = 10) {
  checks <- bt_convergence_checks(max_Rhat, min_ESS, max_error, max_SD_error)
  if (!is.null(max_time)) {
    if (!is.list(max_time) || !is.character(max_time$unit) || length(max_time$unit) != 1L || !max_time$unit %in% names(.time_units)) {
      .engine_error(paste0("Supply 'max_time' as a list with 'time' and a 'unit' of ", paste(names(.time_units), collapse = ", "), "."), "control")
    }
    max_time <- list(time = .control_number(max_time$time, "max_time", null = FALSE), unit = max_time$unit)
  }
  if (!identical(sample_extend, "auto")) sample_extend <- .control_count(sample_extend, "sample_extend", 1L)
  if (!identical(burnin_max_Rhat, "auto")) burnin_max_Rhat <- .control_number(burnin_max_Rhat, "burnin_max_Rhat", 1)
  c(checks, list(max_time = max_time, sample_extend = sample_extend, restarts = .control_count(restarts, "restarts"),
                 max_extend = .control_count(max_extend, "max_extend"), burnin_max_Rhat = burnin_max_Rhat,
                 burnin_extend = .control_count(burnin_extend, "burnin_extend"),
                 burnin_max_extend = .control_count(burnin_max_extend, "burnin_max_extend")))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Failure and growth of the retained sample
#'
#' Apply the enabled limits to the parameters selected by the model package.
#'
#' @section Model and estimand of the convergence rule:
#' For each parameter, take the mean's Monte Carlo standard error \eqn{e},
#' its ratio \eqn{r} to the posterior SD, effective sample size \eqn{N}
#' and scale ratio \eqn{\hat R} from `bt_chain_stats()`. Require
#' \deqn{e\le e_{\max},\quad r\le r_{\max},\quad N\ge N_{\min},\quad\hat R\le R_{\max}.}
#' A missing enabled statistic fails for `required` parameters. A `frozen`
#' parameter always fails. Return the failures and the proposed ratio
#' `growth` of total to current draws.
#'
#' @section Derivation:
#' 1. Drop disabled limits. Compare available values with the remaining
#'    limits. Equality passes. Record each violation in `wrong`.
#' 2. At fixed efficiency, multiplying draws by \eqn{g} multiplies ESS by
#'    \eqn{g} and divides each error by \eqn{\sqrt g}. Solving for \eqn{g}
#'    gives these requests for ESS, absolute error and relative error in order.
#' \deqn{N_{\min}/N,\qquad(e/e_{\max})^2,\qquad(r/r_{\max})^2.}
#' 3. Request two for failed \eqn{\hat R}, a required missing statistic
#'    or a frozen parameter. Return the maximum of one and all requests.
#'
#' @section What must not change:
#' Use failed statistics only. Growth is a planning rule. Passing these
#' limits does not establish convergence.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-autofit.R`.
#' @name bt_check_convergence
#' @noRd
NULL
#' @rdname bt_autofit
#' @order 5
bt_check_convergence <- function(statistics, checks, required = TRUE, frozen = character()) {
  fields <- c(MCMC_error = "max_error", MCMC_SD_error = "max_SD_error", ESS = "min_ESS", R_hat = "max_Rhat")
  if (!is.data.frame(statistics) || !all(c("parameter", names(fields)) %in% names(statistics))) {
    .engine_error("Supply the statistics of bt_chain_stats().", "control")
  }
  limits <- unlist(stats::setNames(checks[fields], names(fields)))
  if (!nrow(statistics) || !length(limits) && !length(frozen)) return(list(failed = character(), growth = 1))
  required <- if (is.logical(required)) rep(required, nrow(statistics)) else statistics$parameter %in% required
  values <- as.matrix(statistics[names(limits)])
  limit <- rep(limits, each = nrow(values))
  ess <- col(values) %in% which(names(limits) == "ESS")
  r_hat <- col(values) %in% which(names(limits) == "R_hat")
  missing <- is.na(values)
  wrong <- !missing & ifelse(ess, values < limit, values > limit)
  growth <- ifelse(ess, limit / values, ifelse(r_hat, 1 + wrong, (values / limit)^2))
  wrong <- wrong | missing & required
  frozen <- statistics$parameter %in% frozen
  bad <- which(rowSums(wrong) > 0 | frozen)
  failed <- vapply(bad, function(i) {
    reasons <- names(limits)[wrong[i, ]]
    paste(c(if (frozen[i]) "constant draws", if (length(reasons)) paste0(reasons, ifelse(missing[i, wrong[i, ]], " unavailable", ""))), collapse = ", ")
  }, "")
  list(failed = stats::setNames(failed, statistics$parameter[bad]), growth = max(1, if (any(frozen) || any(wrong & missing)) 2, growth[wrong & !missing]))
}

.expired <- function(start, control) {
  time <- control$max_time
  !is.null(time) && as.numeric(difftime(Sys.time(), start, units = "secs")) >= time$time * .time_units[[time$unit]]
}

.autofit_warning <- function(message) warning(warningCondition(message, class = "bt_autofit_warning", call = NULL))

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Additional draws per chain
#'
#' Convert the growth request into an automatic extension.
#'
#' @section Model and estimand of the extension size:
#' With \eqn{n} retained draws per chain and `growth` \eqn{g\ge1} from
#' `bt_check_convergence()`, aim for \eqn{gn} draws in total per chain.
#' Return an increment with a ten percent margin subject to the limits
#' in `bt_autofit()`.
#'
#' @section Derivation:
#' 1. Inflate the shortfall \eqn{n(g-1)}. Round `target` to six decimal
#'    places before rounding up to hundreds.
#' 2. Round the cap down to hundreds and apply the minimum last.
#' \deqn{t=\mathrm{round}(1.1 n(g-1),6),\qquad
#' \Delta n=\max(1000,100\min(\lceil t/100\rceil,\lfloor 2n/100\rfloor)).}
#'
#' @section What must not change:
#' The minimum takes precedence even when \eqn{2n<1000}.
#' An infinite request still gives a finite increment.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-autofit.R`.
#' @name bt_extension_draws
#' @noRd
NULL
#' @rdname bt_autofit
#' @order 6
bt_extension_draws <- function(fit, growth) {
  n <- as.double(fit$execution$sample)
  target <- round(n * (growth - 1) * 1.1, 6)
  max(1000, min(ceiling(target / 100), floor(2 * n / 100)) * 100)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Stopping rule for sample extension
#'
#' Continue the fitted chains under the original posterior.
#'
#' @section Model and estimand of sample extension:
#' Let \eqn{S_k} be the retained sample after \eqn{k} extensions and
#' \eqn{F(S_k)} the failures returned by `assess` with `required` true.
#' Return the fit at the first \eqn{k} with no failures, elapsed time at
#' the limit, or \eqn{k} equal to `max_extend`.
#'
#' @section Derivation:
#' 1. Before each allowed extension evaluate `assess` on all retained draws.
#' 2. If failures remain and time permits, `bt_refit()` appends
#'    \eqn{n_{k+1}-n_k} draws per chain, given by `sample_extend` or
#'    `bt_extension_draws()` in automatic mode.
#'
#' @section What must not change:
#' Keep previous sampling draws. A limit can stop extension with failed
#' checks, including when the last permitted sample has yet to be assessed.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-autofit.R`.
#' @name bt_autoextend
#' @noRd
NULL
#' @rdname bt_autofit
#' @order 2
bt_autoextend <- function(fit, control, assess, adapt = 0L, cores = 1L, silent = NULL, module_control = NULL,
                          start = Sys.time()) {
  force(start)
  for (i in seq_len(control$max_extend)) {
    check <- assess(fit, control, TRUE)
    if (!length(check$failed) || .expired(start, control)) break
    n <- if (identical(control$sample_extend, "auto")) bt_extension_draws(fit, check$growth) else control$sample_extend
    fit <- bt_refit(fit, n, adapt, cores, silent = silent, module_control = module_control)
  }
  fit
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Warm-up screening before posterior sampling
#'
#' Choose where to start retaining draws from the model of `bt_fit()`.
#'
#' @section Model and estimand of the warm-up rule:
#' With \eqn{m>1} chains and at least four warm-up draws per chain,
#' an enabled `burnin_max_Rhat` requests that the latest block pass
#' `assess` with the scale ratio limit alone and `required` false.
#' The automatic limit is \eqn{1.7+0.9/m}.
#'
#' @section Derivation:
#' 1. For automatic screening compute \eqn{(17m+9)/(10m)}. Request
#'    `burnin` draws as a temporary sample to obtain the diagnostics.
#' 2. After failure, replace the block with `burnin_extend` further draws
#'    while permitted by the time and count limits and a block size of
#'    at least four. Warn if screening ends in failure.
#' 3. Discard the last warm-up block too. Start the requested sample from
#'    its final state, then apply `bt_autoextend()`.
#'
#' @section What must not change:
#' Warm-up blocks never enter posterior summaries. The time limit on
#' extensions does not suppress the initial sampling run.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-autofit.R`.
#' @name bt_autofit
#' @noRd
NULL
#' Convergence checks and automatic refitting
#'
#' Fit a model and extend its chains until the convergence checks pass. The
#' package that declares the model selects the draws to check.
#'
#' @param max_Rhat Maximum R-hat of any parameter.
#' @param min_ESS Minimum effective sample size of any parameter.
#' @param max_error Maximum Monte Carlo standard error of any parameter.
#' @param max_SD_error Maximum Monte Carlo standard error relative to the
#'   posterior SD. Both errors are positive and the second is at most one. `NULL`
#'   turns any of these criteria off.
#' @param max_time List with `time` and `unit` (`"secs"`,
#'   `"mins"`, `"hours"`, `"days"`, `"weeks"` or `"years"`),
#'   or `NULL` for no limit. This limits retries and extensions. An ongoing run
#'   can exceed the limit and the sampling run after warm-up still takes place.
#' @param sample_extend Draws per chain that an extension adds, or `"auto"` to
#'   choose the number from the statistics that failed.
#' @param restarts Number of further attempts after JAGS fails to initialize.
#' @param max_extend Maximum number of extensions.
#' @param burnin_max_Rhat Maximum R-hat at the end of the warm-up. `"auto"`
#'   uses `1.7 + 0.9 / chains`. Screening requires multiple chains
#'   and at least four burn-in draws per chain. `NULL` disables it.
#' @param burnin_extend,burnin_max_extend Draws per extension of the warm-up and
#'   the maximum number of these extensions.
#' @param statistics Statistics from \code{\link{bt_chain_stats}}, or a
#'   \code{\link{bt_summary}} with chains.
#' @param checks Limits from `bt_convergence_checks` or
#'   `bt_autofit_control`.
#' @param required Names of the parameters that fail if a statistic is
#'   unavailable. `TRUE` stands for all of them and `FALSE` for none.
#' @param model Model from \code{\link{bt_model}} or \code{\link{bt_regression}}.
#' @param ... Settings of \code{\link{bt_fit}}, such as `chains` and
#'   `sample`.
#' @param control Settings from `bt_autofit_control`.
#' @param frozen Names of parameters that fail whatever their statistics are, such as those of
#'   [bt_frozen()].
#' @param assess Function of a fit, the checks and `required`, which returns
#'   the result of `bt_check_convergence`.
#' @param fit Fit to extend.
#' @param adapt,cores,silent,module_control Settings of \code{\link{bt_refit}}.
#' @param start Start of the fitting time.
#' @param growth Factor by which the number of draws has to increase.
#'
#' @details
#' A retry after a backend error increments an explicit seed. Warm-up
#' screening checks the most recent block alone. The assessment receives
#' `required = FALSE` during screening and `TRUE` during sample extension.
#' Draws of the warm-up are never retained.
#' Only the statistics that failed determine `growth`.
#' Restarts and a warm-up that does not converge give a warning of class
#' `bt_autofit_warning`. When the last attempt fails, the error of JAGS is
#' returned.
#'
#' @returns `bt_convergence_checks()` and `bt_autofit_control()` return
#' named lists of validated settings. `bt_check_convergence` returns a list with `failed`, the statistics
#' that failed named by parameter, and `growth`. `bt_autofit` and
#' `bt_autoextend` return a fit, which can still fail the checks when a limit
#' is reached. `bt_extension_draws` returns a number of draws per chain.
#' It adds a ten percent margin to the requested increase, rounds up to
#' hundreds and caps the addition at twice the retained count rounded
#' down to hundreds. A minimum addition of 1000 takes precedence.
#'
#' @examples
#' set.seed(1)
#' draws <- cbind(a = rnorm(1000), b = cumsum(rnorm(1000)))
#' bt_check_convergence(bt_chain_stats(draws, rep(1:2, each = 500)),
#'                      bt_convergence_checks())
#' @rdname bt_autofit
#' @order 1
bt_autofit <- function(model, ..., control, assess) {
  start <- Sys.time()
  settings <- list(...)
  defaults <- lapply(formals(bt_run)[c("chains", "sample", "burnin", "adapt", "cores")], eval)
  settings <- c(settings, defaults[setdiff(names(defaults), names(settings))])
  limit <- control$burnin_max_Rhat
  if (identical(limit, "auto")) limit <- (17 * settings$chains + 9) / (10 * settings$chains)
  screen <- !is.null(limit) && settings$chains > 1L && settings$burnin >= 4L
  first <- settings
  if (screen) first[c("sample", "burnin")] <- list(settings$burnin, 0L)
  for (attempt in 0:control$restarts) {
    if (attempt > 0L && !is.null(settings$seed)) first$seed <- (as.double(settings$seed) + attempt) %% .Machine$integer.max
    fit <- tryCatch(do.call(bt_fit, c(list(model), first)), bt_engine_backend_error = identity)
    if (!inherits(fit, "error")) break
    if (attempt == control$restarts || .expired(start, control)) stop(fit)
    .autofit_warning(paste("JAGS initialization failed. Retrying.", conditionMessage(fit)))
  }
  if (screen) {
    advance <- function(n) bt_refit(fit, n, settings$adapt, settings$cores, discard_previous = TRUE, module_control = settings$module_control)
    checks <- bt_convergence_checks(limit, min_ESS = NULL)
    for (i in 0:control$burnin_max_extend) {
      failed <- assess(fit, checks, FALSE)$failed
      if (!length(failed)) break
      if (i == control$burnin_max_extend || control$burnin_extend < 4L || .expired(start, control)) {
        .autofit_warning(paste("Warm-up R-hat exceeded the threshold for", paste(names(failed), collapse = ", ")))
        break
      }
      fit <- advance(control$burnin_extend)
    }
    fit <- advance(settings$sample)
  }
  bt_autoextend(fit, control, assess, settings$adapt, settings$cores, module_control = settings$module_control, start = start)
}
