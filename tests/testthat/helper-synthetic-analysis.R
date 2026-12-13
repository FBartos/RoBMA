# Construct only from explicitly synthetic, unowned level values. A source
# swap on an existing result must go through the ordinary validation paths.
.test_marginal_analysis <- function(object, classes = "brma", data = list(), fitted = TRUE) {

  stopifnot(is.null(object$source_object), is.null(attr(object, "analysis", exact = TRUE)))
  source <- structure(list(data = data), class = classes)
  if (fitted) {
    types <- intersect(c("averaged", "conditional"), names(object$inference))
    counts <- lapply(object$inference[types], function(blocks) lapply(blocks, lengths))
    n <- max(1L, unlist(counts, use.names = FALSE))
    # These are already calculated marginals. The source supplies only row
    # identities, without a sampled JAGS model or continuation state.
    fit <- as_bayestools_fit(coda::mcmc.list(coda::mcmc(matrix(numeric(), n, 0L))))
    source$priors <- list()
    source <- .test_bind_synthetic_fit(source, fit)
    binding <- BayesTools:::.bt_fitted_projection(fit, list(), list())$binding
    for (type in types) {
      for (parameter in names(object$inference[[type]])) {
        block <- object$inference[[type]][[parameter]]
        stopifnot(!any(vapply(block, function(x) !is.null(attr(x, "bt_level", exact = TRUE)), logical(1))))
        rows <- unique(lengths(block))
        stopifnot(length(rows) == 1L)
        samples <- list()
        attr(samples, "bt_binding") <- binding
        attr(samples, "bt_binding")$source <- binding$source[seq_len(rows)]
        object$inference[[type]][[parameter]] <- BayesTools:::.bt_bind_marginals(block, samples)
      }
    }
  } else {
    source <- .bind_analysis(source, "data")
  }
  object$source_object <- source
  .bind_marginal_analysis(object)
}
