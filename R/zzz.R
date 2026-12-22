.bt_register_external_s3 <- function(pkg, generic, class, fun) {
  register <- function(...) {
    if (isNamespaceLoaded(pkg)) {
      ns <- asNamespace(pkg)
      if (exists(generic, envir = ns, inherits = FALSE)) {
        registerS3method(generic, class, fun, envir = ns)
      }
    }
  }
  setHook(packageEvent(pkg, "onLoad"), register)
  register()
}

.onLoad <- function(libname, pkgname) {
  .bt_register_external_s3("bridgesampling", "bridge_sampler", "bt_fit", bridge_sampler.bt_fit)
  .bt_register_external_s3("bridgesampling", "bridge_sampler", "bt_bridge_result", bridge_sampler.bt_bridge_result)
  .bt_register_external_s3("bridgesampling", "logml", "bt_bridge_result", logml.bt_bridge_result)
  .bt_register_external_s3("bridgesampling", "bf", "bt_bridge_result", bf.bt_bridge_result)
  .bt_register_external_s3("bridgesampling", "bayes_factor", "bt_bridge_result", bayes_factor.bt_bridge_result)
  .bt_register_external_s3("bridgesampling", "post_prob", "bt_bridge_result", post_prob.bt_bridge_result)
  .bt_register_external_s3("bridgesampling", "error_measures", "bt_bridge_result", error_measures.bt_bridge_result)
  invisible(NULL)
}
