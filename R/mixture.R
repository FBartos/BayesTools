# Gating and component choice are distinct. A point alternative can
# be included and still be an atom. The component ID is a sampled node.
bt_mixture <- function(laws) {
  valid <- function(x) inherits(x,"bt_law") && !inherits(x,c("structured_law","bt_mixture")) &&
    is.null(x$contrast) && is.null(attr(x,"multiply_by",exact=TRUE))
  if (!is.list(laws) || length(laws)<2L || !all(vapply(laws,valid,logical(1)))) {
    .law_error("Supply at least two scalar component laws.")
  }
  invisible(lapply(laws,.law_context))
  weights <- vapply(laws,function(x) x$weight,0,USE.NAMES=FALSE)
  if (!is.finite(sum(weights)) || any(weights/sum(weights)==0)) .law_error("Rescale the mixture weights.")
  structure(list(distribution="mixture", laws=unname(laws), probability=weights/sum(weights),
                 weight=sum(weights), lower=min(vapply(laws,function(x) x$lower,0)),
                 upper=max(vapply(laws,function(x) x$upper,0))), class=c("bt_mixture","bt_law"))
}

.mixture_code <- function(law, node, key) {
  choice <- paste0(key,"Choice")
  branches <- paste0(key,"Value",seq_along(law$laws))
  probabilities <- paste(vapply(law$probability,.law_number,""),collapse=",")
  code <- c(sprintf("%s ~ dcat(c(%s))",choice,probabilities),
            vapply(seq_along(branches),function(i) bt_law_jags(law$laws[[i]],branches[i]),""),
            sprintf("%s <- inprod(%s,c(%s))",node,
                    paste0("c(",paste(sprintf("equals(%s,%d)",choice,seq_along(branches)),collapse=","),")"),
                    paste(branches,collapse=",")))
  list(node=choice,code=code)
}

# Enumerate only components that actually participate in the target.
bt_components <- function(laws) {
  if (!is.list(laws) || !length(laws) || !all(vapply(laws,inherits,logical(1),"bt_law"))) {
    .model_stop("Supply a list of active priors.")
  }
  cases <- list(list(laws=laws, probability=1))
  for (j in which(vapply(laws,inherits,logical(1),"bt_mixture"))) {
    x <- laws[[j]]
    if (length(cases)*length(x$laws)>16384) .model_stop("Too many prior components to enumerate.")
    cases <- do.call(c, lapply(cases, function(case) {
      lapply(seq_along(x$laws), function(i) {
        branch <- case
        branch$laws[[j]] <- x$laws[[i]]
        branch$probability <- case$probability*x$probability[i]
        branch
      })
    }))
  }
  cases
}

.mixture_quantile <- function(law,p) {
  q <- lapply(law$laws,bt_quantile,p=p)
  vapply(seq_along(p),function(i) {
    bounds <- range(vapply(q,"[[",0,i))
    if (bounds[1L]==bounds[2L] || p[i]==0) return(bounds[1L])
    if (p[i]==1) return(bounds[2L])
    atoms <- Filter(function(x) x$distribution=="point",law$laws)
    for (a in atoms) {
      right <- bt_cdf(law,a$lower)
      mass <- sum(vapply(atoms,function(x) if (x$lower==a$lower) x$weight else 0,0)) / law$weight
      if (p[i]<=right && p[i]>right-mass) return(a$lower)
    }
    if (bt_cdf(law,bounds[1L])>=p[i]) return(bounds[1L])
    if (bt_cdf(law,bounds[2L])<=p[i]) return(bounds[2L])
    # Invert monotonically. An entire gap between two components can
    # have a constant CDF; the quantile is its leftmost solution.
    for (iteration in seq_len(160L)) {
      mid <- bounds[1L]/2 + bounds[2L]/2
      if (mid==bounds[1L] || mid==bounds[2L]) return(bounds[2L])
      if (bt_cdf(law,mid) >= p[i]) bounds[2L] <- mid else bounds[1L] <- mid
    }
    if (abs(bt_cdf(law,bounds[2L])-p[i])>1e-8) .law_error("Cannot resolve this mixture quantile. Rescale its components.")
    bounds[2L]
  },0)
}
