# Prototype: the orbit sampler of the full-model R-squared of a budget core
# under gate_action = "remove" (src/samplers/BTR2Orbit.h), behind the internal
# option BayesTools.prototype_R2_orbit (default FALSE; measured on MetaCentrum
# before it becomes a pull request). With the option set, JAGS_fit() declares
# every core that removes and has at least two units with an observed marker
#   BayesTools_orbit_<k> ~ dbt_r2_orbit(<r>, <eta>[1:U], c(<open_u>, ...),
#                                       c(<a>, <b>), c(<alpha_u>, ...), <k>)
# naming the full-model total r, the Gamma coordinates of all units (open,
# gated and absent), each unit's effective open flag, the Beta parameters and
# the shapes. The marker's density is 0 at 0 whatever its parents, so the
# posterior is the same; the factory verifies the declaration on the graph.
# sampler_policy = "jags" drops the declarations. The fit records the
# declarations, the factory's decisions and the move's counters in
# attr(fit, "sampler_declarations")$r2_orbit.

.bt_sampler_orbit_prefix <- "BayesTools_orbit_"

# Whether the prototype is switched on for a fit (never under "jags").
.bt_r2_orbit_enabled <- function(policy){
  isTRUE(getOption("BayesTools.prototype_R2_orbit", FALSE)) && !identical(policy$name, "jags")
}

# The declarations of the cores of a prior list: one row per core that
# removes and has at least two units, with its marker statement.
.bt_sampler_r2_orbit_declarations <- function(prior_list){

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
    rows[[k]] <- data.frame(id = k, marker = marker, prior = name, total = nodes$variable,
                            units = core$n_units, line = line, stringsAsFactors = FALSE)
  }
  if(length(rows) == 0L){
    return(data.frame(id = integer(), marker = character(), prior = character(), total = character(),
                      units = integer(), line = character(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

# Before a model is compiled: drops the decisions and counters of an earlier
# model of this process.
.bt_r2_orbit_reset <- function(){
  invisible(.Call("BayesTools_r2_orbit_reset", PACKAGE = "BayesTools"))
}

# The decisions and counters since the last call (which it clears), as a data
# frame, or NULL without any declaration in the process's last model.
.bt_r2_orbit_take <- function(){

  report <- .Call("BayesTools_r2_orbit_report", TRUE, PACKAGE = "BayesTools")
  if(is.null(report)) NULL else as.data.frame(report, stringsAsFactors = FALSE)
}

.bt_r2_orbit_counts <- c("proposals", "accepted", "rejected_likelihood", "rejected_domain", "skipped",
                         "moves_closed", "moves_open", "moves_orbit", "exact_draws", "evaluations", "exhausted")

# The sum of the counters of reports (workers, or a fit and its extension);
# the decisions are those of the first report that has them.
.bt_r2_orbit_add <- function(...){

  reports <- Filter(Negate(is.null), list(...))
  if(length(reports) == 0L){
    return(NULL)
  }
  out <- reports[[1L]]
  for(report in reports[-1L]){
    matched <- match(out$id, report$id)
    for(count in .bt_r2_orbit_counts){
      out[[count]] <- out[[count]] + ifelse(is.na(matched), 0, report[[count]][matched])
    }
  }
  out
}

# The record of a fit: the declarations with the factory's decision and the
# counters of the run ('report').
.bt_r2_orbit_record <- function(declared, report){

  record <- declared[, c("id", "marker", "prior", "total", "units")]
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

# The record after an extension: the counters of the extension added.
.bt_r2_orbit_record_extend <- function(record, report){

  if(is.null(record) || is.null(report)){
    return(record)
  }
  matched <- match(record$id, report$id)
  for(count in .bt_r2_orbit_counts){
    record[[count]] <- record[[count]] + ifelse(is.na(matched), 0, report[[count]][matched])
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
