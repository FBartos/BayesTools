# One schema for neutral marker observations. Sampler metadata live on
# the graph, so unrelated models cannot inherit policy from this fit.
bt_sampler_program <- function(model, groups, sites, gaussian=NULL, orbit=NULL,
                               domain=FALSE, branches=0L, grid=c(0,0,0),
                               rules=3L, min_acceptance=0) {
  if (!inherits(model,"bt_model") || length(model$sampler_plan)) .model_stop("Supply an unmarked model.")
  claimed <- unlist(lapply(groups,function(x) x$nodes),use.names=FALSE)
  if (!length(claimed) || anyDuplicated(claimed) || !all(claimed %in% names(sites))) {
    .model_stop("Every sampler needs distinct declared sites.")
  }
  if (!is.logical(domain) || length(domain)!=1L || is.na(domain) ||
      !is.numeric(grid) || length(grid)!=3L || any(!is.finite(grid) | grid<0) ||
      !.draw_integer(rules,3L) || !.law_scalar(min_acceptance) ||
      min_acceptance<0 || min_acceptance>1) .model_stop("Invalid sampler policy.")
  for (group in groups) {
    if (identical(group$method,"R2Orbit")) {
      if (!is.list(orbit) || !identical(orbit,bt_r2_orbit(model,orbit$r2,orbit$amounts,orbit$gates)) ||
          !identical(group$nodes,unname(model$bindings[c(orbit$r2,orbit$amounts)]))) {
        .model_stop("Rebuild the orbit declaration from this model.")
      }
      for (j in seq_along(orbit$gates)) {
        expected <- if (!is.na(orbit$gates[j])) unname(model$gates[[orbit$gates[j]]])
        site <- sites[[group$nodes[j+1L]]]
        if (!identical(site$gate,expected) || length(site$active)) .model_stop("Inconsistent orbit gate.")
      }
    }
    if (identical(group$method,"GaussianJoint")) {
      if (!domain || !identical(gaussian$X,model$data$X[,gaussian$index,drop=FALSE]) ||
          !identical(as.numeric(gaussian$y),as.numeric(model$data$y)) ||
          !identical(group$nodes[seq_along(gaussian$ids)],gaussian$nodes)) {
        .model_stop("Invalid Gaussian sampling design.")
      }
    }
  }
  marker <- if (isTRUE(domain)) "drmplan" else "dbtplan"
  fields <- as.list.environment(model,all.names=TRUE)
  added <- list()
  code <- character()
  methods <- c("GatedSlice","FactorSlice","CorrectedSlice","CorrectedBlock","GatedCorrectedBlock",
               "ScreenedFinite","FiniteReadout","GaussianJoint","IndependentBiasJoint",
               "LocationBlock","JointCluster","LocationScale","R2Orbit")
  roles <- c("intercept","coefficient","scale","parameter","indicator","branch",
             "bias_slope","weight","innovation")
  entries <- list()
  for (g in seq_along(groups)) {
    group <- groups[[g]]
    gauss <- group$method=="GaussianJoint"
    payload <- "1,1,1,1"
    if (gauss) {
      added$jointY <- as.numeric(gaussian$y)
      added$jointX <- as.numeric(gaussian$X)
      added$jointFixed <- as.numeric(gaussian$fixed_offset)
      context <- paste("jointFixed[i] +",gaussian$offset)
      code <- c(code,sprintf("for(i in 1:N){ jointOffset[i] <- %s }",context))
      payload <- "jointY[],jointX[],prec[],jointOffset[]"
      if (length(gaussian$innovations)) {
        code <- c(code,sprintf("for(i in 1:N){ jointLoading[i] <- %s }",gaussian$loading))
        payload <- sprintf("jointY[],jointX[],c(prec[],jointLoading[],%s),jointOffset[]",gaussian$membership)
      }
    }
    for (k in seq_along(group$nodes)) {
      key <- group$nodes[[k]]
      s <- sites[[key]]
      if (!identical(unname(s$node),unname(key)) || !isTRUE(group$method %in% methods) ||
          !isTRUE(s$role %in% roles) || !.law_scalar(s$scale) || s$scale<=0) {
        .model_stop("Invalid sampler site or method.")
      }
      index <- length(entries)+1L
      entries[[index]] <- s
      finite <- s$role %in% c("indicator","branch")
      normal <- gauss && k<=length(gaussian$ids)
      probability <- if (gauss && finite) model$inclusion[[s$id]] else 0
      settings <- c(g,match(group$method,methods),index,group$coarse,
        min_acceptance,grid,rules,
        group$method=="FiniteReadout",match(s$role,roles),s$scale,
        if (!finite) 0 else if (s$role=="branch") branches else 2,
        if (is.null(s$shift)) 0 else s$shift, if (normal) gaussian$mean[k] else 0,
        if (normal) gaussian$sd[k] else 0,if (normal) gaussian$group[k] else probability,
        length(group$nodes))
      if (!gauss && !is.null(s$transport)) {
        if (length(s$transport)!=3L || s$transport[3L]<=0) .model_stop("Invalid joint gate transport.")
        settings[15:17] <- s$transport
      }
      if (group$method=="R2Orbit") {
        settings[15:16] <- if (k==1L) c(orbit$a,orbit$b) else c(orbit$alpha[k-1L],0)
      }
      if (length(settings)!=18L || any(!is.finite(settings)) || s$scale<=0) {
        .model_stop("Invalid sampler declaration.")
      }
      arguments <- payload
      if (!is.null(s$working)) {
        w <- s$working
        if (!finite || gauss || !isTRUE(w$predictor %in% c("linear","eta","meanY","selectedMean","sampledMean")) ||
            nrow(w$X)!=length(w$y) || length(w$weight)!=length(w$y)) .model_stop("Invalid gate chart.")
        suffix <- paste0("move",index)
        rows <- seq_along(w$y)
        if (!is.null(w$blocks)) {
          settings[17L] <- -2
          rows <- unlist(w$blocks, use.names=FALSE)
          if (!identical(sort(as.integer(rows)),seq_along(w$y)) || any(w$weight!=1)) {
            .model_stop("Gaussian blocks must partition the observations without likelihood powers.")
          }
          if (is.matrix(w$covariance)) {
            # For a known covariance the factor never changes between draws.
            if (length(w$blocks)!=1L || nrow(w$covariance)!=length(rows)) .model_stop("Invalid fixed covariance.")
            added[[paste0(suffix,"Factor")]] <- c(-length(rows),t(chol(w$covariance)))
            precision <- paste0(suffix,"Factor[]")
          } else {
            if (length(w$blocks)!=length(w$covariance)) .model_stop("Missing covariance declaration.")
            parts <- paste(lengths(w$blocks),w$covariance,sep=",")
            precision <- paste0("c(",paste(parts, collapse=","),")")
          }
          added[[paste0(suffix,"Row")]] <- as.numeric(rows)
          code <- c(code,sprintf("for(i in 1:N){ %sOffset[i] <- %s[%sRow[i]] }",suffix,w$predictor,suffix))
          offset <- paste0(suffix,"Offset[]")
        } else {
          settings[17L] <- -1
          added[[paste0(suffix,"Weight")]] <- as.numeric(w$weight)
          variance <- if (is.null(w$se)) NULL else {
            added[[paste0(suffix,"V")]] <- as.numeric(w$se^2)
            paste0(suffix,"V[i]",if (w$spread) " + spread[i]^2")
          }
          term <- if (is.null(variance)) "prec[i]" else paste0("1 / (",variance,")")
          code <- c(code,sprintf("for(i in 1:N){ %sPrec[i] <- %sWeight[i] * %s }",suffix,suffix,term))
          precision <- paste0(suffix,"Prec[]")
          offset <- paste0(w$predictor,"[]")
          if (!is.null(w$loading)) {
            settings[17L] <- -3
            code <- c(code,sprintf("for(i in 1:N){ %sLoading[i] <- %s }",suffix,w$loading))
            precision <- sprintf("c(%s,%sLoading[],%s)",precision,suffix,w$membership)
          }
        }
        added[[paste0(suffix,"Y")]] <- as.numeric(w$y[rows])
        added[[paste0(suffix,"X")]] <- as.numeric(w$X[rows,,drop=FALSE])
        arguments <- paste0(suffix,"Y[],",suffix,"X[],",precision,",",offset)
      }
      param <- paste0("rmControl",index)
      active <- paste0("rmActive",index)
      added[[param]] <- as.numeric(settings)
      added[[active]] <- if (is.null(s$active)) -1 else as.numeric(s$active)
      gate <- if (is.null(s$gate)) "1" else s$gate
      code <- c(code,sprintf("rmMark[%d] ~ %s(%s,%s,%s[],%s[],%s)",index,marker,key,gate,active,param,arguments))
    }
  }
  added$rmMark <- rep(1,length(entries))
  # Preserve the physical likelihood before sampler-only observations
  # and their deterministic parents are added to the fitted graph.
  if (is.null(fields$replay) && !length(model$gates)) {
    fields$replay <- list(program=model$program, data=model$data)
  }
  fields$program <- sub("}\\s*$",paste(c(code,"}"),collapse="\n"),fields$program)
  if (length(intersect(names(added),names(fields$data)))) .model_stop("Reserved sampler data name.")
  fields$data <- c(fields$data,added)
  if (domain) fields$modules <- unique(c(fields$modules,"RoBMA"))
  fields$sampler_plan <- groups
  fields$sampler_sites <- entries
  bt_record("bt_model",fields)
}

.bind_samplers <- function(model,control) {
  if (!is.list(control) || !.valid_ids(names(control)) ||
      !all(names(control) %in% c("gates","blocks","probabilities","orbit"))) {
    .model_stop("Specify sampler controls by name.")
  }
  for (flag in intersect(names(control),c("gates","blocks"))) {
    if (!isTRUE(control[[flag]]) && !isFALSE(control[[flag]])) .model_stop("Use logical sampler switches.")
  }
  groups <- sites <- list()
  for (s in model$sites) {
    if (is.null(s$law)) {
      s$role <- "indicator"
      s$scale <- 1
      s$term <- s$id
    } else {
      s$role <- "coefficient"
      s$term <- model$groups[[s$id]]
      s$scale <- bt_sampler_scale(s$law)
      if (!isTRUE(control$gates)) s$active <- NULL
    }
    sites[[s$node]] <- s
  }
  add <- function(method,nodes) {
    groups[[length(groups)+1L]] <<- list(method=method,nodes=unname(nodes),coarse=FALSE)
  }
  if (!is.null(control$probabilities)) {
    ids <- control$probabilities
    if (!is.character(ids) || !.valid_ids(ids) || !all(ids %in% names(model$gates))) {
      .model_stop("Request conditional probabilities by inclusion group.")
    }
    for (gate in model$gates[ids]) {
      if (!gate %in% names(sites)) .model_stop("This group has no direct Bernoulli site.")
      add("FiniteReadout",gate)
    }
  }
  budget <- control$orbit
  if (!is.null(budget)) {
    if (!is.list(budget) || !length(budget$amounts)) .model_stop("Supply a declared R-squared budget.")
    nodes <- unname(model$bindings[c(budget$r2,budget$amounts)])
    for (j in seq_along(budget$gates)) if (!is.na(budget$gates[j])) {
      sites[[nodes[[j+1L]]]]$gate <- unname(model$gates[[budget$gates[j]]])
    }
    add("R2Orbit",nodes)
  }
  claimed <- unlist(lapply(groups,function(g) g$nodes),use.names=FALSE)
  remaining <- sites[setdiff(names(sites),claimed)]
  continuous <- Filter(function(s) s$role=="coefficient",remaining)
  if (isTRUE(control$blocks)) {
    blocks <- split(names(continuous),vapply(continuous,function(s) s$term,""))
    for (nodes in blocks) if (length(nodes)>1L) {
      add("FactorSlice",nodes)
      continuous[nodes] <- NULL
    }
  }
  if (isTRUE(control$gates)) {
    for (site in continuous) if (!is.null(site$gate)) add("GatedSlice",site$node)
  }
  if (!length(groups)) return(model)
  bt_sampler_program(model,groups,sites,orbit=budget)
}
