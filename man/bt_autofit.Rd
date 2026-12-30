\name{bt_autofit}
\alias{bt_autofit}
\alias{bt_autoextend}
\alias{bt_autofit_control}
\alias{bt_convergence_checks}
\alias{bt_check_convergence}
\alias{bt_extension_draws}
\title{Convergence checks and automatic refitting}
\description{
Fit a model and extend its chains until the convergence checks pass. The
package that declares the model selects the draws to check.
}
\usage{
bt_convergence_checks(max_Rhat = 1.05, min_ESS = 500, max_error = NULL,
  max_SD_error = NULL)

bt_autofit_control(max_Rhat = 1.05, min_ESS = 500, max_error = NULL,
  max_SD_error = NULL, max_time = list(time = 60, unit = "mins"),
  sample_extend = 1000, restarts = 10, max_extend = 10,
  burnin_max_Rhat = NULL, burnin_extend = 500, burnin_max_extend = 10)

bt_check_convergence(statistics, checks, required = TRUE, frozen = character())

bt_autofit(model, ..., control, assess)

bt_autoextend(fit, control, assess, adapt = 0L, cores = 1L, silent = NULL,
  module_control = NULL, start = Sys.time())

bt_extension_draws(fit, growth)
}
\arguments{
\item{max_Rhat}{Maximum R-hat of any parameter.}
\item{min_ESS}{Minimum effective sample size of any parameter.}
\item{max_error}{Maximum Monte Carlo standard error of any parameter.}
\item{max_SD_error}{Maximum Monte Carlo standard error relative to the
posterior SD. Both errors are positive and the second is at most one. \code{NULL}
turns any of these criteria off.}
\item{max_time}{List with \code{time} and \code{unit} (\code{"secs"},
\code{"mins"}, \code{"hours"}, \code{"days"}, \code{"weeks"} or \code{"years"}),
or \code{NULL} for no limit. The limit is checked before each further run of JAGS.}
\item{sample_extend}{Draws per chain that an extension adds, or \code{"auto"} to
choose the number from the statistics that failed.}
\item{restarts}{Number of further attempts after JAGS fails to initialize.}
\item{max_extend}{Maximum number of extensions.}
\item{burnin_max_Rhat}{Maximum R-hat at the end of the warm-up. \code{"auto"}
depends on the number of chains. With \code{NULL}, the warm-up is not checked.}
\item{burnin_extend, burnin_max_extend}{Draws per extension of the warm-up and
the maximum number of these extensions.}
\item{statistics}{Statistics from \code{\link{bt_chain_stats}}, or a
\code{\link{bt_summary}} with chains.}
\item{checks}{Limits from \code{bt_convergence_checks} or
\code{bt_autofit_control}.}
\item{required}{Names of the parameters that fail if a statistic is
unavailable. \code{TRUE} stands for all of them and \code{FALSE} for none.}
\item{model}{Model from \code{\link{bt_model}} or \code{\link{bt_regression}}.}
\item{...}{Settings of \code{\link{bt_fit}}, such as \code{chains} and
\code{sample}.}
\item{control}{Settings from \code{bt_autofit_control}.}
\item{frozen}{Names of parameters that fail whatever their statistics are, such as those of
\code{\link{bt_frozen}()}.}
\item{assess}{Function of a fit, the checks and \code{required}, which returns
the result of \code{bt_check_convergence}.}
\item{fit}{Fit to extend.}
\item{adapt, cores, silent, module_control}{Settings of \code{\link{bt_refit}}.}
\item{start}{Start of the fitting time.}
\item{growth}{Factor by which the number of draws has to increase.}
}
\value{
\code{bt_check_convergence} returns a list with \code{failed}, the statistics
that failed named by parameter, and \code{growth}. \code{bt_autofit} and
\code{bt_autoextend} return a fit, which can still fail the checks when a limit
is reached. \code{bt_extension_draws} returns a number of draws per chain.
}
\details{
A restart uses the next seed. Draws of the warm-up are never retained.
Only the statistics that failed determine \code{growth}.
Restarts and a warm-up that does not converge give a warning of class
\code{bt_autofit_warning}. When the last attempt fails, the error of JAGS is
returned.
}
\examples{
set.seed(1)
draws <- cbind(a = rnorm(1000), b = cumsum(rnorm(1000)))
bt_check_convergence(bt_chain_stats(draws, rep(1:2, each = 500)),
                     bt_convergence_checks())
}
