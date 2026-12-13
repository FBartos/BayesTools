\name{bt_model}
\alias{bt_model}
\alias{bt_regression}
\alias{bt_fit}
\alias{bt_refit}
\alias{bt_formula_at}
\alias{bt_record}
\title{Compile and fit a model with explicit inclusion groups}
\description{A declaration gives each parameter a prior, JAGS binding and group. A group with a null law shares a single indicator across all its coordinates. Fit a new source or extend one from its stored terminal states. A regression uses the same fitted design for sampling and prediction.}
\usage{
bt_model(syntax, data, priors, nodes = names(priors), groups = names(priors), nulls = list(),
    derived = character())

bt_regression(design, likelihood, data, priors, nulls = list(), derived = character(),
    scale = NULL, auxiliary = list())

bt_fit(model, ...)

bt_refit(fit, sample, adapt = 0L, cores = 1L, discard_previous = FALSE)

bt_formula_at(fit, newdata = NULL, coefficients = NULL)

bt_record(type, fields)
}
\arguments{
\item{discard_previous}{If true, treat all earlier draws as warm-up. Continue from their terminal states and keep only the new draws.}
\item{cores}{Number of worker processes for independent chains. One runs sequentially.}
\item{scale}{Optional aligned design for a natural SD times an exponential predictor.}
\item{auxiliary}{Named scalar laws for latent coordinates, in compiler order.}
\item{syntax}{A JAGS model block without declarations for the priors supplied here.}
\item{data}{Named list of numeric arrays. In a regression the predictor supplies X and N.}
\item{priors}{Named list of prior laws, one per coordinate.}
\item{nodes}{Distinct scalar JAGS names in prior order.}
\item{groups}{One inclusion group per coordinate.}
\item{nulls}{Named list of null laws. A gate applies to every coordinate in its group.}
\item{derived}{Additional scalar monitors named by their public coordinate IDs.}
\item{design}{Training design from \code{bt_design()}.}
\item{likelihood}{JAGS statements using the linear predictor eta and the number of rows N.}
\item{model}{A compiled declaration.}
\item{...}{Sampling settings passed to \code{bt_run()}.}
\item{fit}{A current fitted source.}
\item{sample}{Number of additional retained draws per chain.}
\item{adapt}{Adaptation draws when rebuilding the sampler.}
\item{newdata}{Optional data frame of new settings.}
\item{coefficients}{Optional numeric matrix with one column for each design ID.}
\item{type}{Record class name.}
\item{fields}{Named fields for a locked record.}
}
\value{The model and fit are locked records. Prediction returns one row per draw and one column per setting. The record constructor is for package developers.}
\examples{
d <- bt_design(~x, data.frame(x = c(1,2,3)))
p <- prior("normal", list(0,1))
m <- bt_regression(d, "for(i in 1:N){ y[i] ~ dnorm(eta[i],4) }",
                   list(y = c(0,1,1)), list(mu_intercept=p, mu_x=p))
fit <- bt_fit(m, chains=2L, sample=250L, adapt=500L, burnin=100L, seed=21L)
colMeans(bt_formula_at(fit))
}
