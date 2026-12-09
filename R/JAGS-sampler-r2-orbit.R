# The orbit sampler of the full-model R-squared of a budget core under
# gate_action = "remove" (src/samplers/BTR2Orbit.h), the rule "r2_orbit" of
# sampler_policy = "default" (R/JAGS-sampler-policy.R). Under the rule,
# JAGS_fit() declares every core that removes and has at least two units with
# an observed marker
#   BayesTools_orbit_<k> ~ dbt_r2_orbit(<r>, <eta>[1:U], c(<open_u>, ...),
#                                       c(<a>, <b>), c(<alpha_u>, ...), <k>)
# naming the full-model total r, the Gamma coordinates of all units (open,
# gated and absent), each unit's effective open flag, the Beta parameters and
# the shapes. The marker's density is 0 at 0 whatever its parents, so the
# posterior is the same; the factory verifies the declaration on the graph.
# Without a policy and under "jags" nothing is declared. The fit records the
# declarations, the factory's decisions and the move's counters in
# attr(fit, "sampler_declarations")$r2_orbit, and the policy record has one
# choice per declared core.

.bt_sampler_orbit_prefix <- "BayesTools_orbit_"

# Whether the policy of a fit (NULL without one) has the rule "r2_orbit".
.bt_r2_orbit_enabled <- function(policy){
  "r2_orbit" %in% policy$rules
}

# The declarations of the cores of a prior list: one row per core that
# removes and has at least two units, with its marker statement and the
# formula that owns it ('parameter': one of the fit's 'formula_parameters',
# NA for a budget bound outside them, such as the prior list of a
# JAGS_formula() output passed to JAGS_fit()).
.bt_sampler_r2_orbit_declarations <- function(prior_list, formula_parameters = character()){

  rows <- list()
  for(name in names(prior_list)){
    core <- prior_list[[name]]
    if(!is.prior.R2_budget(core) || !.bt_R2_removes(core) || core$n_units < 2L){
      next
    }
    nodes <- .bt_R2_core_nodes(core)
    k <- length(rows) + 1L
    marker <- paste0(.bt_sampler_orbit_prefix, k)
    num <- .JAGS_prior_number
    eta_base <- .bt_jags_parameter_base(nodes$eta[[1L]])
    open <- .bt_R2_core_unit_open_syntax(core, nodes)
    line <- paste0(
      marker, " ~ dbt_r2_orbit(", nodes$variable, ", ", eta_base, "[1:", core$n_units, "], c(",
      paste(open, collapse = ", "), "), c(", num(core$a), ", ", num(core$b), "), c(",
      paste(vapply(core$unit_alpha, num, character(1)), collapse = ", "), "), ", k, ")"
    )
    parameter <- if(isTRUE(core$parameter %in% formula_parameters)) core$parameter else NA_character_
    rows[[k]] <- data.frame(id = k, marker = marker, parameter = parameter, prior = name, total = nodes$variable,
                            units = core$n_units, line = line, stringsAsFactors = FALSE)
  }
  if(length(rows) == 0L){
    return(data.frame(id = integer(), marker = character(), parameter = character(), prior = character(),
                      total = character(), units = integer(), line = character(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# The columns of a declaration in the record of a fit.
.bt_r2_orbit_declared <- c("id", "marker", "parameter", "prior", "total", "units")

# Before a model is compiled: a new compile generation, under which the
# factory records the model's decisions and counters; the caller keeps it
# with the model (attribute "r2_orbit_generation").
.bt_r2_orbit_reset <- function(){
  .Call("BayesTools_r2_orbit_reset", PACKAGE = "BayesTools")
}

# The decisions and counters of a compile generation since the last call
# (which clears the counters), as a data frame, or NULL without any
# declaration in that model (or without a generation).
.bt_r2_orbit_take <- function(generation){

  if(is.null(generation)) return(NULL)
  report <- .Call("BayesTools_r2_orbit_report", generation, TRUE, PACKAGE = "BayesTools")
  if(is.null(report)) NULL else as.data.frame(report, stringsAsFactors = FALSE)
}

.bt_r2_orbit_counts <- c("proposals", "accepted", "rejected_likelihood", "rejected_domain", "skipped",
                         "moves_closed", "moves_open", "moves_orbit", "exact_draws", "evaluations", "exhausted")

# The report of the parallel workers of one run (a list, NULL for a worker
# without a report): the counters summed; where the workers' decisions on a
# core differ, the status "mixed" with each worker's decision as the reason.
.bt_r2_orbit_workers <- function(reports){

  present <- Filter(Negate(is.null), reports)
  if(length(present) == 0L){
    return(NULL)
  }
  out <- present[[1L]]
  for(report in present[-1L]){
    matched <- match(out$id, report$id)
    for(count in .bt_r2_orbit_counts){
      out[[count]] <- out[[count]] + ifelse(is.na(matched), 0, report[[count]][matched])
    }
  }
  for(i in seq_len(nrow(out))){
    decisions <- vapply(reports, function(report){
      k <- match(out$id[[i]], report$id)
      if(is.na(k)) return("not reported")
      paste0(report$status[[k]], if(!is.na(report$reason[[k]])) paste0(" (", report$reason[[k]], ")"))
    }, character(1))
    if(length(unique(decisions)) > 1L){
      out$status[[i]] <- "mixed"
      out$reason[[i]] <- paste0("worker ", seq_along(decisions), ": ", decisions, collapse = "; ")
    }
  }
  out
}

# The report of successive runs of a fit (a run and its extension, each
# compiled anew or continued): the decisions of the latest run that reports
# a core, the counters summed over the runs (a run that declined a core
# counts no moves).
.bt_r2_orbit_runs <- function(previous, latest){

  if(is.null(previous) || is.null(latest)){
    return(if(is.null(latest)) previous else latest)
  }
  matched <- match(latest$id, previous$id)
  for(count in .bt_r2_orbit_counts){
    latest[[count]] <- latest[[count]] + ifelse(is.na(matched), 0, previous[[count]][matched])
  }
  rbind(latest, previous[!previous$id %in% latest$id, , drop = FALSE])
}

# The record of a fit: the declarations with the factory's decision and the
# counters of the run ('report').
.bt_r2_orbit_record <- function(declared, report){

  record <- declared[, .bt_r2_orbit_declared]
  matched <- if(is.null(report)) rep(NA_integer_, nrow(record)) else match(record$id, report$id)
  pick <- function(field, missing) if(is.null(report)) rep(missing, nrow(record)) else report[[field]][matched]
  record$status <- ifelse(is.na(matched), "not reported", pick("status", NA_character_))
  record$reason <- pick("reason", NA_character_)
  record$embedded <- pick("embedded", NA_character_)
  record$claimed <- pick("claimed", NA_integer_)
  for(count in .bt_r2_orbit_counts){
    record[[count]] <- pick(count, NA_real_)
  }
  record
}

# The record after an extension (which compiles the model again, so the
# factory decides again): the decision of the extension for each core it
# reports, and its counters added.
.bt_r2_orbit_record_extend <- function(record, report){

  if(is.null(record) || is.null(report)){
    return(record)
  }
  matched <- match(record$id, report$id)
  reported <- !is.na(matched)
  for(field in c("status", "reason", "embedded", "claimed")){
    record[[field]][reported] <- report[[field]][matched[reported]]
  }
  for(count in .bt_r2_orbit_counts){
    record[[count]][reported] <- record[[count]][reported] + report[[count]][matched[reported]]
  }
  record
}

# The move's acceptance rate of each core of a fit (accepted / proposals).
.bt_r2_orbit_acceptance <- function(fit){

  record <- attr(fit, "sampler_declarations", exact = TRUE)$r2_orbit
  if(is.null(record)){
    return(NULL)
  }
  stats::setNames(record$accepted / record$proposals, record$prior)
}
