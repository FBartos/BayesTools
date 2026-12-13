# Supply test descriptors at the same provider boundary as a model package.
.local_hypothesis_backend <- function(backend, env = parent.frame()){

  original <- .hypothesis_model_backends
  force(backend)
  testthat::local_mocked_bindings(
    .hypothesis_model_backends = function(provider = NULL){
      if(!is.null(provider)) provider$density_backends <- list(backend)
      original(provider)
    },
    .package = "BayesTools", .env = env
  )
}
