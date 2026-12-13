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
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal) {
    result <- object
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
  if (marginal) {
    inference <- result[["inference"]]
    binding <- attr(inference, "marginal_binding", exact = TRUE)
    owner <- attr(fit, "source_owner", exact = TRUE)
    if (!is.environment(binding) || !environmentIsLocked(binding) ||
        !identical(binding, attr(result, "marginal_binding", exact = TRUE)) ||
        !identical(binding$owner, owner) ||
        !identical(binding$inclusion, inference[["inference"]]) ||
        !identical(binding$index, .marginal_analysis_index(inference, owner))) invalid()
  }
  invisible(stamp)
}

# A stamp on the outer result alone cannot detect an inference block taken
# from another fit. The shared binding survives serialization of the complete
# result. Store compact level identities and the scalar BF results used by
# summaries. A refresh computes a local copy without changing the owner.
.bind_marginal_analysis <- function(object) {
  source <- object[["source_object"]]
  stamp <- .require_analysis(source)
  binding <- new.env(parent = emptyenv())
  binding$owner <- attr(source[["fit"]], "source_owner", exact = TRUE)
  binding$inclusion <- object[["inference"]][["inference"]]
  binding$index <- .marginal_analysis_index(object[["inference"]], binding$owner)
  lockEnvironment(binding, bindings = TRUE)
  attr(object, "analysis") <- stamp
  attr(object, "marginal_binding") <- binding
  attr(object[["inference"]], "marginal_binding") <- binding
  object
}

.marginal_analysis_index <- function(inference, owner) {
  invalid <- function() {
    .stop_refit_required("Invalid marginal projection. Recompute marginal_means() from the fitted model.")
  }
  if (!is.list(inference)) invalid()
  lapply(c("averaged", "conditional"), function(type) {
    blocks <- inference[[type]]
    if (is.null(blocks)) return(NULL)
    if (!is.list(blocks) || length(names(blocks)) != length(blocks) || anyDuplicated(names(blocks))) invalid()
    lapply(blocks, function(block) {
      ids <- names(block)
      if (!is.list(block) || length(ids) != length(block) || anyDuplicated(ids)) invalid()
      # Some levels condition on different events. Check each separately.
      levels <- lapply(ids, function(id) {
        level <- attr(block[[id]], "bt_level", exact = TRUE)
        if (!is.null(owner) && (!is.list(level) || !identical(level$id, id) ||
            !is.list(level$source) || !identical(level$source$owner, owner) ||
            !identical(level$source$view, FALSE))) invalid()
        list(id = id, key = level$key, event = level$source$event)
      })
      list(parameter = attr(block, "parameter", exact = TRUE), levels = levels)
    })
  })
}

# Only statistical consumers read and verify numeric values, and only for
# the requested terms. BayesTools verifies each level against its own rows.
.require_marginal_values <- function(object, types, parameters) {
  fit <- object[["source_object"]][["fit"]]
  if (is.null(fit)) return(invisible(NULL))
  for (type in unique(types)) {
    blocks <- object[["inference"]][[type]]
    for (parameter in intersect(parameters, names(blocks))) {
      BayesTools::bt_marginal_values(fit, blocks[[parameter]])
    }
  }
  invisible(NULL)
}
