\name{bt_run}
\alias{bt_run}
\alias{bt_extend}
\title{Run JAGS and continue saved chains}
\usage{
bt_run(program, data, monitor, chains = 3L, sample = 5000L, burnin = 2000L,
  adapt = 500L, thin = 1L, seed = NULL, inits = NULL, silent = TRUE, cores = 1L, modules = character(),
  worker_output = "", module_control = NULL)

bt_extend(run, sample, adapt = 0L, cores = 1L, discard_previous = FALSE, silent = NULL,
    worker_output = "", module_control = NULL)
}
\arguments{
\item{worker_output}{Optional log file in an existing directory for parallel worker output. The empty string disables capture.}
\item{module_control}{Optional list with functions \code{begin(previous, config, workers)} and \code{end(config)} and a configuration named \code{config}. The first function installs process-local acceleration data before model compilation. The second may return serializable cache data for the next run. Supply the hooks again when extending. They must leave the target distribution unchanged.}
\item{discard_previous}{If true, treat all earlier draws as warm-up. Continue from their terminal states and keep only the new draws.}
\item{modules}{Installed R packages with a JAGS module matching the package name. Each worker loads its own module. Saved chains require matching package versions.}
\item{cores}{Number of worker processes for independent chains. One runs sequentially.}
  \item{program}{One character string containing the JAGS model. Supply
    realized inputs in \code{data}. JAGS data blocks are unsupported.}
  \item{data}{A named list of numeric or logical scalars, vectors or arrays.
    Use \code{list()} for no inputs and \code{NA} for missing observations.
    Names within arrays and other R metadata are discarded.}
  \item{monitor}{Distinct JAGS monitor names. Each requested trace must be
    available and finite at every retained iteration.}
  \item{chains}{Positive integer number of chains. Serial evaluation requests
    one thread. On macOS each serial chain runs in its own sequential
    JAGS call because the dispatch backend can ignore the thread count.}
  \item{sample}{Positive number of draws to retain per chain in this call.}
  \item{burnin}{Number of draws to discard per chain after adaptation.}
  \item{adapt}{Number of draws allocated to sampler adaptation on this call.
    Set to zero to disable adaptation. JAGS can skip unnecessary adaptation.}
  \item{thin}{Positive integer number of iterations per draw.}
  \item{seed}{Optional integer seed. An explicit seed preserves the caller's
    random number stream. Otherwise chain seeds come from that stream.}
  \item{inits}{Optional named list of initial values or one such list per
    chain. The engine supplies the random number generator fields.}
  \item{silent}{Logical. Suppress compilation messages and progress bars.}
  \item{run}{An unchanged result of \code{bt_run()} or \code{bt_extend()}.}
}
\description{
Compile and sample a JAGS model or extend all chains from their saved
terminal states. The input run stays unchanged.
}
\details{
The counts for adaptation, burn-in and sampling are whole numbers in units
of \code{thin} iterations. The first public iteration is
\code{(adapt + burnin) * thin + 1}. Extension appends to this schedule
and records its own adaptation separately. An incomplete requested
adaptation produces a warning.

Save with \code{saveRDS()} and restore with \code{readRDS()}. Extension
requires the same JAGS and rjags versions and the same available modules
and sampler settings. JAGS rebuilds its samplers from the last parameter
and generator states. Adaptive samplers can follow a different path from
an uninterrupted run because their tuning history is not saved.

Invalid requests, missing monitors, backend errors and changes to a saved
run raise a condition inheriting from \code{bt_engine_error}.
}
\value{
A serializable \code{bt_run} list. The \code{chains} field is a
\code{coda::mcmc.list} with JAGS column names. The record includes
\code{program}, \code{data}, \code{monitor}, \code{end_state} for each
chain, the cumulative per-chain \code{sample} count, original settings,
the initial adaptation result, the extension history, backend versions,
a schema version and a fingerprint. No live JAGS model is retained.
}
\examples{
\dontrun{
run <- bt_run("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }",
              list(y = 0.2), "mu", chains = 2L, sample = 200L, seed = 12L)
longer <- bt_extend(run, 100L)
summary(longer$chains)
}
}
