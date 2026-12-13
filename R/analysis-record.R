# All public brma methods enter here, including cached print and coefficient
# methods. Only constructors and successful chain extensions issue a binding.
.bind_analysis <- function(object, state) {
  source <- switch(state,
    data = NULL, priors = NULL,
    fitted = BayesTools::bt_source_id(object[["fit"]]),
    stop("Unknown analysis state.", call. = FALSE)
  )
  attr(object, "analysis") <- list(version = 1L, state = state, source = source)
  object
}

.require_analysis <- function(object) {
  invalid <- function() {
    .stop_refit_required(
      "Unsupported or inconsistent analysis. Refit with the matched RoBMA and BayesTools releases."
    )
  }
  if (inherits(object, "marginal_means.brma")) {
    expected <- attr(object, "analysis", exact = TRUE)
    object <- object[["source_object"]]
    if (!inherits(object, "brma") || is.null(expected) ||
        !identical(expected, attr(object, "analysis", exact = TRUE))) invalid()
  }
  if (!inherits(object, "brma")) return(invisible(NULL))
  stamp <- attr(object, "analysis", exact = TRUE)
  if (!is.list(stamp) || !identical(names(stamp), c("version", "state", "source")) ||
      !identical(stamp$version, 1L) || !is.character(stamp$state) ||
      length(stamp$state) != 1L || is.na(stamp$state)) invalid()
  fit <- object[["fit"]]
  valid <- switch(stamp$state,
    data = is.null(fit) && is.null(object[["priors"]]) && is.null(stamp$source),
    priors = is.null(fit) && !is.null(object[["priors"]]) &&
      inherits(object, "only_priors.brma") && is.null(stamp$source),
    fitted = inherits(fit, "BayesTools_fit") && !inherits(fit, "BayesTools_draws_view") &&
      !is.null(object[["priors"]]) &&
      identical(stamp$source, tryCatch(BayesTools::bt_source_id(fit),
        BayesTools_refit_required = function(e) invalid())),
    FALSE
  )
  if (!isTRUE(valid)) invalid()
  if (inherits(object, "zplot_brma") &&
      !identical(object[["zplot"]][["source"]], stamp$source)) invalid()
  invisible(stamp)
}
