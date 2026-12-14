.register_external_s3 <- function(pkg, generic, class, fun) {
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
  .register_external_s3("bridgesampling", "logml", "brma", logml.brma)
  .register_external_s3("bridgesampling", "bridge_sampler", "brma", bridge_sampler.brma)
  .register_external_s3("bridgesampling", "bf", "brma", bf.brma)
  .register_external_s3("bridgesampling", "bayes_factor", "brma", bayes_factor.brma)
  .register_external_s3("bridgesampling", "post_prob", "brma", post_prob.brma)
  invisible(NULL)
}
