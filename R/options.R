# Keep session policy separate from the fitted declaration. All options
# in one call are checked before any value is published.
.option_state <- new.env(parent = emptyenv())

.option_defaults <- function() {
  cores <- parallel::detectCores()
  list(
    max_cores = if (is.na(cores)) 1L else max(1L, cores - 1L),
    native_threads = NA_integer_, check_scaling = TRUE, silent = FALSE, jags.worker_output = "",
    autocompute.loo = FALSE, autocompute.waic = FALSE, autocompute.marglik = FALSE,
    cluster_likelihood.n_gamma = 15L, selection.cache_max_bytes = "auto",
    selection.cache_retain = FALSE, selection.sampler = "slice.coarse",
    selection.coarse_min_acceptance = .9,
    selection.coarse_grid = c(mean = .05, variance = .05, log_weight = .01),
    selection.coarse_max_rules = 3L, sampler.gates = TRUE, sampler.blocks = TRUE,
    sampler.joint = "auto", sampler.nested.weights = TRUE, sampler.probabilities = character(),
    default_UISD.effect = .5, default_UISD.heterogeneity = .25, default_UISD.mods = .25,
    default_UISD.scale = .5, default_lograte.sd = 1, default_informed_priors.mods = .5,
    default_informed_priors.scale = .5, default_bias_weightfunction.alpha = 1,
    default_bias_PET.scale = 1, default_bias_PEESE.scale = 5
  )
}

.option_name <- function(name, available) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !name %in% available) {
    .invalid("Unmatched or ambiguous option. Supply an exact public option name.")
  }
}

.option_value <- function(name, value, old) {
  if (identical(old, value)) return(value)
  fail <- function(message) .invalid(paste0("Option '", name, "' ", message))
  if (name=="selection.sampler") {
    if (!is.character(value) || length(value)!=1L || is.na(value)) fail("must name one sampler.")
    deprecated <- c(default="jags.default",coarse_corrected="slice.coarse")
    if (value %in% names(deprecated)) {
      warning(warningCondition(paste("Use",deprecated[[value]],"in place of",value),
        class=c("RoBMA_deprecated_option_value","RoBMA_deprecated"),call=NULL))
      value <- deprecated[[value]]
    }
    if (!value %in% c("jags.default","slice","slice.coarse")) fail("must be jags.default, slice or slice.coarse.")
    return(unname(value))
  }
  if (name=="sampler.joint") {
    if (!is.character(value) || length(value)!=1L ||
        !value %in% c("auto","off","gaussian","location","bias","clustered","clustered.scale")) {
      fail("must name a supported joint sampling policy.")
    }
    return(unname(value))
  }
  if (name=="sampler.probabilities") {
    if (!is.character(value) || !is.null(dim(value)) || anyNA(value) ||
        any(!nzchar(value)) || anyDuplicated(value)) fail("needs distinct indicator names.")
    return(unname(value))
  }
  if (name=="selection.coarse_min_acceptance") {
    if (!is.numeric(value) || length(value)!=1L || !is.finite(value) || value<0 || value>1) fail("must be in [0,1].")
    return(as.numeric(value))
  }
  if (name=="selection.coarse_grid") {
    if (!is.numeric(value) || !is.null(dim(value)) || length(value)!=3L ||
        !setequal(names(value),names(old)) || any(!is.finite(value) | value<0)) {
      fail("needs nonnegative mean, variance and log_weight steps.")
    }
    return(value[names(old)])
  }
  if (name=="selection.coarse_max_rules") {
    if (!.positive(value) || value!=floor(value) || value<3 || value>.Machine$integer.max) fail("needs at least three rules.")
    return(as.integer(value))
  }
  if (name %in% c("sampler.gates","sampler.blocks","sampler.nested.weights")) {
    if (!isTRUE(value) && !isFALSE(value)) fail("must be TRUE or FALSE.")
    return(isTRUE(value))
  }
  if (name == "selection.cache_max_bytes") {
    if (identical(value,"auto")) return(value)
    if (!is.numeric(value) || length(value)!=1L || !is.finite(value) || value<0 ||
        value!=floor(value) || value > 2^53-1) fail("must be a nonnegative byte count or auto.")
    return(as.numeric(value))
  }
  if (name %in% c("silent", "selection.cache_retain", "check_scaling", "autocompute.loo", "autocompute.waic", "autocompute.marglik")) {
    if (!is.logical(value) || length(value) != 1L || !is.null(dim(value)) || is.na(value)) {
      fail("must be TRUE or FALSE.")
    }
    return(unname(value))
  }
  if (name == "cluster_likelihood.n_gamma") {
    if (!.positive(value) || value < 3 || value > .Machine$integer.max || value != floor(value)) {
      fail("must be an integer of at least three.")
    }
    return(as.integer(value))
  }
  if (name %in% c("max_cores", "native_threads")) {
    if (name == "native_threads" && length(value) == 1L &&
        (is.logical(value) || is.numeric(value)) && is.na(value) && !is.nan(value)) return(NA_integer_)
    if (!.positive(value) || !is.null(dim(value)) || value > .Machine$integer.max || value != floor(value)) {
      fail("must be an integer greater than zero.")
    }
    return(as.integer(value))
  }
  if (name == "jags.worker_output" && (!is.character(value) || length(value) != 1L ||
                                      is.na(value) || (nzchar(value) && !dir.exists(dirname(value))))) {
    fail("must be a file path or an empty string.")
  }
  if (name == "jags.worker_output") return(value)
  if (startsWith(name, "default_")) {
    if (!is.numeric(value) || !is.null(dim(value)) || length(value) != 1L || !is.finite(value)) {
      fail("must be a finite number.")
    }
    if (value <= 0) fail("must be > 0.")
    return(unname(value))
  }
  # A sampler option is actionable only if the graph can honor it.
  .unsupported(paste("Changing option", name))
}

RoBMA.options <- function(...) {
  if (is.null(.option_state$settings)) .option_state$settings <- .option_defaults()
  updates <- list(...)
  values <- .option_state$settings
  if (length(updates)) {
    keys <- names(updates)
    if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
      .invalid("All options must be named with unique nonempty names.")
    }
    for (key in keys) {
      .option_name(key, names(values))
      values[[key]] <- .option_value(key, updates[[key]], values[[key]])
    }
    .option_state$settings <- values
    if ("selection.cache_max_bytes" %in% keys) {
      .option_state$budget <- NULL
      selection_cache_info(clear = TRUE)
    }
  }
  invisible(values)
}

RoBMA.get_option <- function(name) {
  values <- RoBMA.options()
  .option_name(name, names(values))
  values[[name]]
}

.autocompute <- function(object) {
  opts <- RoBMA.options()
  predictive <- function(fit, compute) {
    tryCatch(compute(fit), RoBMA_glmm_numerical_error = function(err) {
      warning(paste("The model was fitted but predictive scores were unavailable.", conditionMessage(err)),
              call. = FALSE)
      fit
    })
  }
  if (opts$autocompute.loo) object <- predictive(object, add_loo)
  if (opts$autocompute.waic) object <- predictive(object, add_waic)
  if (opts$autocompute.marglik) object <- add_marglik(object)
  object
}

estimate_unit_information_sd <- function(sei, ni) {
  complete <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
    all(is.finite(x) & x > 0)
  if (!complete(sei) || !complete(ni) || length(sei) != length(ni)) {
    .invalid("Supply equally long, complete vectors of positive standard errors and sample sizes.")
  }
  # Scale both sums so that the squares of extreme precisions never occur.
  unit <- min(sei)
  largest <- max(ni)
  result <- unit * (sqrt(largest) * sqrt(sum(ni / largest) / sum((unit / sei)^2)))
  if (!is.finite(result) || result == 0) .invalid("The unit information SD cannot be represented. Rescale the response.")
  result
}

.factor_contrast <- function(n, contrasts, type) {
  .flag(contrasts, "contrasts")
  if (!is.null(dim(n))) .invalid("Supply a level count or a vector of levels.")
  k <- if (length(n) == 1L) n else length(n)
  if (!is.numeric(k) || !is.finite(k) || k != floor(k) || k < 2L) {
    .invalid("Not enough degrees of freedom to define contrasts.")
  }
  if (!contrasts || type == "independent") return(diag(k))
  plan <- BayesTools::bt_design(~group, data.frame(group = factor(seq_len(k))), contrast = type)
  plan$contrasts$group
}

contr.meandif <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "meandif")
contr.orthonormal <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "orthonormal")
contr.independent <- function(n, contrasts = TRUE) .factor_contrast(n, contrasts, "independent")
