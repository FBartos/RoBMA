#' @rdname interpret
#' @method interpret default
#' @order 2
interpret.default <- function(object, ...) .invalid("Supply a fitted brma analysis.")

# See `.interpret_effect()` for interval levels and evidence orientation.
.interpret_record <- function(section, item, kind, source = NA_character_, row = NA_character_,
                              label = NA_character_, text = NA_character_, parameter = NA_character_,
                              units = NA_character_, conditioning = NA_character_,
                              central = NA_character_, value = NA_real_, limits = c(NA_real_, NA_real_),
                              probs = c(NA_real_, NA_real_), bf = NA_real_,
                              name = NA_character_, bound = NA_character_) {
  evidence <- kind == "evidence"
  data.frame(record_id = paste(section, item, kind, sep = "."), kind = kind, section = section,
    item_id = item, source = source, row = row, order = 0, label = label, text = text,
    parameter = parameter, units = units, conditioning = conditioning, central_name = central,
    central_value = value, lower_value = limits[1L], upper_value = limits[2L], lower_prob = probs[1L],
    upper_prob = probs[2L], interval_level = diff(probs), BF_value = bf, BF_name = name,
    BF_scale = if (evidence) "linear" else NA_character_,
    BF_orientation = if (evidence) "inclusion_over_exclusion" else NA_character_,
    BF_bound_operator = bound, BF_canonical_value = bf, BF_canonical_bound_operator = bound,
    BF_canonical_orientation = if (evidence) "target_over_complement" else NA_character_,
    BF_target = NA_character_, BF_complement = NA_character_, stringsAsFactors = FALSE)
}

# See `.interpret_effect()` for reciprocal evidence and bounds.
.interpret_text <- function(records, digits = NULL, averaged, scientific = TRUE) {
  d_est <- if (is.null(digits)) 3L else digits
  format_value <- function(x) formatC(x, format = "f", digits = d_est)
  vapply(seq_len(nrow(records)), function(i) {
    r <- records[i, ]
    if (r$kind == "header") return(r$text)
    if (r$kind == "evidence") {
      bf <- r$BF_value
      if (is.na(bf)) return(paste("Evidence is unavailable for", r$label))
      if (bf == 1 && is.na(r$BF_bound_operator)) return(paste("No evidence for or against", r$label))
      strength <- if (abs(log(bf)) > log(10)) "Strong" else if (abs(log(bf)) > log(3)) "Moderate" else "Weak"
      operator <- if (is.na(r$BF_bound_operator)) "=" else r$BF_bound_operator
      name <- r$BF_name
      if (bf < 1 || (bf == 1 && operator == "<")) {
        direction <- "against"
        bf <- 1 / bf
        name <- switch(name, BF10 = "BF01", BFrf = "BFfr", BFpb = "BFbp", "Exclusion BF")
        operator <- switch(operator, "<" = ">", ">" = "<", "=")
      } else direction <- "in favor of"
      return(sprintf("%s evidence %s %s (%s %s %s).", strength, direction, r$label, name,
                     operator, .fmt_bf_values(bf, digits = digits, scientific = scientific, log = FALSE)))
    }
    if (!is.finite(r$central_value)) return(paste("No eligible draws for", r$label))
    conditional <- if (is.na(r$conditioning)) "" else paste0(" (", r$conditioning, ")")
    sprintf("%s:%s %s %s = %s, %g%% CrI [%s, %s]%s.", r$label,
            if (averaged) " model-averaged" else "", r$central_name, r$parameter,
            format_value(r$central_value), 100 * r$interval_level,
            format_value(r$lower_value), format_value(r$upper_value), conditional)
  }, "")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Posterior summaries in interpretation records
#'
#' `interpret.brma()` summarizes transformed pooled draws and coefficient blocks.
#'
#' @section Model and estimand of the reported center:
#' Let \eqn{x_s} be draws of the displayed quantity, restricted to the
#' corresponding inclusion event when requested. Report their posterior
#' mean or median and quantiles at `probs`. By default an exponentiated
#' pooled effect uses a kernel mode on the transformed scale.
#'
#' @section Derivation:
#' 1. Average \eqn{x_s} or take their sample median. An empty sample gives
#'    a missing center. The mode of a constant sample is its common value.
#' 2. Otherwise `stats::density()` approximates
#'    \eqn{\hat f(x)=(Sh)^{-1}\sum_s\varphi((x-x_s)/h)} on its default grid
#'    with bandwidth \eqn{h}. Return the first grid point attaining the maximum.
#' 3. `.interpret_record()` stores the sample quantiles with interval level
#'    \eqn{p_{\mathrm{upper}}-p_{\mathrm{lower}}} and the inclusion Bayes
#'    factor \eqn{B} (posterior odds divided by prior odds). `interpret.brma()`
#'    matches bounds by row ID using `BayesTools::bt_table_rows()` and
#'    `BayesTools::bt_table_cells()`.
#' 4. For evidence against inclusion, `.interpret_text()` displays \eqn{1/B}
#'    and reverses the inequality. Moderate and strong evidence require
#'    \eqn{|\log B|} strictly above \eqn{\log 3} and \eqn{\log 10}, respectively.
#'
#' @section What must not change:
#' Use the intended draw population before taking nonlinear summaries.
#' Keep full precision and the inclusion direction in the records.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-introspection.R`
#'
#' @param x Display-scale draws.
#' @param central Requested center.
#' @return A scalar estimate.
#' @noRd
.interpret_effect <- function(x, central) {
  if (!length(x)) return(NA_real_)
  if (central == "mean") return(mean(x))
  if (central == "median") return(stats::median(x))
  if (all(x == x[1L])) return(x[1L])
  d <- stats::density(x)
  d$x[which.max(d$y)]
}

# See `.interpret_effect()` for centers and intervals.
#' @name interpret
#' @title Interpret a fitted meta-analysis
#'
#' @description Creates a concise textual interpretation of fitted RoBMA
#' \code{brma} objects.
#'
#' @details Select the sections to report with `scope`. Inclusion evidence is
#' stored in the inclusion direction even when the text reports the reciprocal.
#' Use the print method to change precision without recomputing estimates. The
#' effect is [pooled_effect()] with bias adjustment and equal weight per
#' retained row. Output conversion and transformation apply only to this
#' effect. Heterogeneity is [pooled_heterogeneity()] on the fitted scale,
#' reported separately for each fitted scale group. Moderator and scale
#' estimates use the same coefficient basis as the default summary. Check
#' `summary(object)$metadata$original_scale_unavailable` before interpreting
#' the units of interactions with omitted lower-order terms.
#'
#' @param object A fitted meta-analysis.
#'
#' @param output_measure Effect measure for the returned locations. The default
#' retains the fitted measure. See [predict.brma()] for conversions.
#'
#' @param transform Transformation for the pooled effect, as in
#' [pooled_effect()].
#'
#' @param conditional For a model-averaged fit, summarize each estimate given
#' inclusion of its own component. The pooled effect uses the location event
#' and each pooled SD uses its heterogeneity event. Inclusion Bayes factors
#' still use all draws.
#'
#' @param scope Use \code{"core"} for component evidence and pooled estimates,
#' \code{"all"} for all sections, or a vector of \code{"components"},
#' \code{"estimates"}, \code{"moderators"}, \code{"scale"} and \code{"bias"}.
#'
#' @param probs Two distinct probabilities defining the credible interval.
#'
#' @param central Choose \code{"mean"} or \code{"median"}. The default reports
#' the posterior mean, or the kernel mode for an exponentiated pooled effect.
#'
#' @param priors Include the fitted prior declarations after the interpretation.
#'
#' @param digits Number of decimal places to print. By default, three, and Bayes
#' factors use adaptive precision. The records retain unrounded values.
#'
#' @param scientific Use \code{1.234 x 10^6} notation for large or very small
#' Bayes factors.
#'
#' @param ... The deprecated `output_scale` alias for `output_measure` is
#' accepted with a warning. Leave empty when printing.
#'
#' @param x An interpretation result.
#'
#' @return A printable `interpret.brma` character vector. The `records` attribute
#' contains unrounded estimates, interval limits and evidence. The `scope`,
#' `conditional` and optional `priors` attributes record the request. Printing
#' returns the object invisibly.
#'
#' @seealso [summary.brma()], [pooled_effect()]
#' @order 1
#' @rdname interpret
#' @method interpret brma
interpret.brma <- function(object, output_measure = NULL, transform = NULL, conditional = FALSE,
                           scope = "core", probs = c(.025, .975), central = NULL,
                           priors = FALSE, digits = NULL, scientific = TRUE, ...) {
  a <- .analysis(object)
  dots <- list(...)
  if (length(dots)) {
    if (!identical(names(dots), "output_scale") || !is.null(output_measure)) {
      .invalid("Supply only supported interpretation settings.")
    }
    warning("The output_scale argument is deprecated. Use output_measure.", call. = FALSE)
    if (!is.null(dots$output_scale)) {
      if (!is.character(dots$output_scale) || length(dots$output_scale) != 1L || is.na(dots$output_scale)) {
        .invalid("Use one output scale.")
      }
      aliases <- c(D = "SMD", COHENSD = "SMD", SMD = "SMD", R = "COR", COR = "COR",
                   CORRELATION = "COR", Z = "ZCOR", ZCOR = "ZCOR", FISHERSZ = "ZCOR",
                   LOGOR = "OR", OR = "OR", Y = "GEN", NONE = "GEN")
      key <- toupper(gsub("[^A-Za-z0-9]", "", dots$output_scale))
      if (!key %in% names(aliases)) .invalid("Unknown deprecated 'output_scale'.")
      output_measure <- aliases[[key]]
    }
  }
  .flag(priors, "priors")
  if (.flag(conditional, "conditional") && !a$averaged) {
    .invalid("Conditional interpretation requires a model-averaged fit.")
  }
  sections <- c("components", "estimates", "moderators", "scale", "bias")
  if (!is.character(scope) || !length(scope) || any(!scope %in% c("all", "core", sections))) {
    .invalid("Choose core, all, components, estimates, moderators, scale or bias.")
  }
  if ("all" %in% scope) scope <- sections
  if ("core" %in% scope) scope <- c(setdiff(scope, "core"), "components", "estimates")
  scope <- unique(scope)
  if (length(.estimate_probs(probs)) != 2L) .invalid("Choose two distinct interval probabilities.")
  probs <- sort(probs)
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  effect_mode <- is.null(central) && identical(toupper(transform), "EXP")
  central <- if (is.null(central)) "mean" else match.arg(central, c("mean", "median"))
  summary <- summary(object, probs = unique(c(probs[1L], .5, probs[2L])), conditional = conditional,
                     include_mcmc_diagnostics = FALSE)
  rows <- list(.interpret_record("model", "header", "header", text = paste0(summary$name, ".")))
  key <- function(x) gsub("[^[:alnum:]]+", "_", x)
  # Evidence always has the inclusion orientation in the numerical record.
  # A bound and its direction are carried into the displayed reciprocal.
  for (section in intersect(c("components", "moderators", "scale", "bias"), scope)) {
    table <- switch(section, moderators = summary$inclusion_mods, scale = summary$inclusion_scale,
                    summary$inclusion_components)
    if (!inherits(table, "bt_table") || !nrow(table) || (section == "bias" && "components" %in% scope)) next
    r_df <- BayesTools::bt_table_rows(table)
    c_df <- BayesTools::bt_table_cells(table)
    bounds_vec <- rep(NA_character_, nrow(table))
    if (nrow(c_df)) {
      sub_c <- c_df[c_df$column == "inclusion_BF" & !is.na(c_df$bound_operator), , drop = FALSE]
      if (nrow(sub_c)) {
        pos <- match(sub_c$row_id, r_df$id)
        ok <- !is.na(pos)
        bounds_vec[pos[ok]] <- sub_c$bound_operator[ok]
      }
    }
    for (i in seq_len(nrow(table))) {
      pr_i <- as.numeric(table$prior_prob[i])
      if (is.na(pr_i) || pr_i <= 0 || pr_i >= 1) next
      row <- rownames(table)[i]
      if (section == "bias" && row != "Publication Bias") next
      type <- if (section == "moderators") "location" else section
      label <- if (section %in% c("components", "bias")) {
        if (row == "Effect") "the effect" else tolower(row)
      } else paste(type, "term", row)
      item <- if (section %in% c("components", "bias")) key(tolower(row)) else
        paste0(type, "_inclusion.", key(row))
      rows[[length(rows) + 1L]] <- .interpret_record(section, item, "evidence",
        source = paste0(type, "_tests"), row = row, label = label,
        bf = as.numeric(table$inclusion_BF[i]),
        name = switch(row, Effect = "BF10", Heterogeneity = "BFrf", "Publication Bias" = "BFpb", "BF"),
        bound = bounds_vec[i])
    }
  }
  estimate <- function(x, item, label, parameter, source, section = "estimates", center = central,
                       event = NULL, row = parameter) {
    x <- as.numeric(x)
    limits <- if (length(x)) stats::quantile(x, probs, names = FALSE) else c(NA_real_, NA_real_)
    .interpret_record(section, item, "estimate", source, row, label, parameter = parameter,
      conditioning = if (conditional && !is.null(event)) paste("conditional on", event, "inclusion") else NA_character_,
      central = center, value = .interpret_effect(x, center), limits = limits, probs = probs)
  }
  if ("estimates" %in% scope) {
    pooled <- pooled_effect(object, output_measure = output_measure, transform = transform,
                            probs = probs, conditional = conditional)
    measure <- if (is.null(output_measure)) a$measure else toupper(output_measure)
    units <- switch(measure, SMD = "standardized mean difference", ZCOR = "Fisher's z",
                    COR = "correlation", GEN = "effect", RD = "risk difference",
                    if (identical(toupper(transform), "EXP")) measure else paste("log", measure))
    rows[[length(rows) + 1L]] <- estimate(pooled, "effect", "Pooled effect", units, "pooled_effect",
      center = if (effect_mode) "mode" else central, event = "effect")
    tau_groups <- names(.sd_components(a, "all"))
    tau_pub <- .component_labels(a$mv, tau_groups, "id")
    if (length(tau_groups) == 1L) {
      tau_val <- tryCatch(pooled_heterogeneity(object, probs = probs, conditional = conditional),
                          RoBMA_input_error = function(e) numeric())
      rows[[length(rows) + 1L]] <- estimate(tau_val, "heterogeneity", "Pooled heterogeneity", "tau",
                                           "pooled_heterogeneity", event = "heterogeneity")
    } else {
      for (idx_t in seq_along(tau_groups)) {
        id <- tau_pub[idx_t]
        tau_val <- tryCatch(
          pooled_heterogeneity(object, probs = probs, conditional = conditional, component = tau_groups[idx_t]),
          RoBMA_input_error = function(e) numeric()
        )
        item <- paste("heterogeneity", key(id), sep = ".")
        label <- paste("Pooled heterogeneity for", id)
        rows[[length(rows) + 1L]] <- estimate(tau_val, item, label, "tau", "pooled_heterogeneity",
                                             event = "heterogeneity")
      }
    }
  }
  for (block in .summary_blocks(object, a, FALSE)) {
    section <- switch(block$section, location = "moderators", common = "estimates", block$section)
    if (!section %in% scope || (section == "estimates" && !identical(block$labels, "rho"))) next
    index <- if (conditional) block$event else rep(TRUE, nrow(block$values))
    for (j in seq_along(block$labels)) {
      id <- block$labels[j]
      prefix <- switch(section, moderators = "Location", scale = "Scale", bias = "Publication-bias", "Allocation")
      target_tag <- if (section == "scale" && !is.null(block$scale_target) && nzchar(block$scale_target)) {
        block$scale_target
      } else if (section == "scale" && !is.null(block$root_label) && nzchar(block$root_label)) {
        paste0("tau(", block$root_label, ")")
      } else NULL
      item <- if (section == "estimates") {
        "rho"
      } else if (!is.null(target_tag)) {
        paste0("scale_estimate.", key(target_tag), ".", key(id))
      } else {
        paste0(key(tolower(prefix)), "_estimate.", key(id))
      }
      lbl_out <- if (!is.null(target_tag)) paste0(prefix, " estimate (", target_tag, ")") else paste(prefix, "estimate")
      param_out <- if (!is.null(target_tag)) paste0(target_tag, ": ", id) else id
      rows[[length(rows) + 1L]] <- estimate(block$values[index, j], item, lbl_out,
        param_out, paste0(section, "_estimates"), section, event = param_out)
    }
  }
  records <- do.call(rbind, rows)
  records$order <- seq_len(nrow(records)) - 1
  records$record_id <- make.unique(records$record_id)
  class(records) <- c("BayesTools_interpret_records", "data.frame")
  value <- .interpret_text(records, digits, a$averaged, scientific = scientific)
  names(value) <- make.unique(ifelse(records$kind == "header", "model",
                                    paste(records$section, records$item_id, sep = ".")))
  prior_text <- if (priors) c("Prior distributions", utils::capture.output(print_prior(object)))
  structure(value, class = c("interpret.brma", "character"), scope = scope,
            conditional = conditional, priors = prior_text, records = records,
            averaged = a$averaged, digits = digits, scientific = scientific)
}

#' @rdname interpret
#' @method print interpret.brma
#' @order 2
print.interpret.brma <- function(x, digits = NULL, scientific = NULL, ...) {
  .no_dots(...)
  if (is.null(digits) && is.null(scientific)) {
    txt <- as.character(x)
  } else {
    d <- if (is.null(digits)) attr(x, "digits", exact = TRUE) else .validate_digits(digits)
    sci <- if (is.null(scientific)) attr(x, "scientific", exact = TRUE) else .flag(scientific, "scientific")
    if (is.null(sci)) sci <- TRUE
    records <- attr(x, "records", exact = TRUE)
    avg <- isTRUE(attr(x, "averaged", exact = TRUE))
    txt <- if (is.data.frame(records)) .interpret_text(records, d, avg, scientific = sci) else as.character(x)
  }
  cat(c(txt, attr(x, "priors")), sep = "\n")
  invisible(x)
}

# Resolve the budget on demand and share it across the chains of a fit.
.cache_budget <- function() {
  size <- RoBMA.get_option("selection.cache_max_bytes")
  if (!identical(size, "auto")) return(size)
  if (is.null(.option_state$budget)) {
    available <- tryCatch({
      memory <- ps::ps_system_memory()
      if (is.null(memory[["avail"]])) memory[["available"]] else memory[["avail"]]
    }, error = function(e) NULL)
    if (!.positive(available)) {
      warning("Available RAM was unavailable. Specify selection.cache_max_bytes to enable caching.", call.=FALSE)
      available <- 0
    }
    .option_state$budget <- floor(min(2^32, available/4))
  }
  .option_state$budget
}

#' @title Inspect the selection likelihood cache
#'
#' @description Inspect or clear the bounded selection-normalizer cache in the
#' current R process.
#'
#' @details Exact likelihoods and coarse proposals use distinct keys in one
#' bounded process-local cache. The components share the byte limit. The
#' automatic limit is the smaller of one quarter of available memory and 4 GiB.
#' Set \code{selection.cache_max_bytes} to zero to disable caching. With
#' \code{selection.cache_retain = TRUE}, the fitted object stores the cache.
#' Saved entries increase memory use and file size. Compatible entries are
#' restored when extending a fit, within the current byte limit. Removing the
#' saved cache preserves the posterior and sampler reports.
#'
#' @param clear Clear the selected process cache before reporting.
#'
#' @param component Use `"all"` for totals and both components, `"exact"` for
#' likelihoods, or `"coarse"` for proposals.
#'
#' @return A data frame with a `component` column and the counters
#' `capacity_bytes`, `allocated_bytes`, `peak_bytes`, `entries`, `hits`,
#' `misses`, `evictions`, `resets` and `allocation_failures`. With `component =
#' "all"`, the rows are `total`, `exact` and `coarse`. The `available`
#' attribute is `TRUE`.
#'
#' @seealso [remove_selection_cache()], [RoBMA.options()]
selection_cache_info <- function(clear = FALSE, component = c("all", "exact", "coarse")) {
  .flag(clear, "clear")
  component <- match.arg(component)
  mask <- if (!clear) 0L else switch(component,all=3L,exact=1L,coarse=2L)
  stats <- .Call(C_rm_selection_cache, as.numeric(.cache_budget()), mask)
  fields <- c("capacity_bytes","allocated_bytes","peak_bytes","entries","hits","misses",
              "evictions","resets","allocation_failures")
  values <- matrix(stats,3L,byrow=TRUE,dimnames=list(c("total","exact","coarse"),fields))
  if (component != "all") values <- values[component,,drop=FALSE]
  out <- data.frame(component = rownames(values), values, row.names=NULL)
  attr(out, "available") <- TRUE
  out
}

# Fit-scoped state is exchanged separately from the graph and its
# parameters.
.selection_lifecycle <- function(spec) {
  if (is.null(spec$selection)) return(NULL)
  list(begin=.begin_normalizers, end=.end_normalizers,
       config=list(bytes=.cache_budget(), retain=RoBMA.get_option("selection.cache_retain")))
}

.begin_normalizers <- function(previous, config) {
  .Call(C_rm_selection_cache, config$bytes, TRUE)
  for (state in previous) {
    if (!is.null(state) && identical(state$format,1L) &&
        identical(state$endian,.Platform$endian) && config$bytes > 0) {
      .Call(C_rm_selection_snapshot, state$entries)
    }
  }
  invisible(NULL)
}

.end_normalizers <- function(config) {
  if (!config$retain) return(NULL)
  list(format=1L, endian=.Platform$endian, entries=.Call(C_rm_selection_snapshot,NULL))
}

#' @title Remove a saved selection cache
#'
#' @description Removes retained selection-normalizer cache entries from a fitted
#' object without changing its draws, inference, or ability to obtain more draws.
#'
#' @details Exact likelihoods and coarse proposals use distinct keys in one
#' bounded process-local cache. The components share the byte limit. The
#' automatic limit is the smaller of one quarter of available memory and 4 GiB.
#' Set \code{selection.cache_max_bytes} to zero to disable caching. With
#' \code{selection.cache_retain = TRUE}, the fitted object stores the cache.
#' Saved entries increase memory use and file size. Compatible entries are
#' restored when extending a fit, within the current byte limit. Removing the
#' saved cache preserves the posterior and sampler reports.
#'
#' @param object A fitted meta-analysis.
#'
#' @return The fitted object with its retained selection cache removed.
#'
#' @seealso [selection_cache_info()]
#'
#' @examples
#' \dontrun{
#' old <- RoBMA.get_option("selection.cache_retain")
#' RoBMA.options(selection.cache_retain = TRUE)
#' dat <- data.frame(yi = c(.1, .2, -.2, .25, .3, .2), study = rep(1:3, each = 2), esid = 1:6)
#' V <- diag(.04, 6)
#' fit <- bselmodel.mv(yi, V = V, random = ~ 1 | study / esid, data = dat, measure = "SMD")
#' path <- tempfile(fileext = ".rds")
#' saveRDS(fit, path)
#' fit <- update(readRDS(path), sample_extend = 1000)
#' fit <- remove_selection_cache(fit)
#' RoBMA.options(selection.cache_retain = old)
#' }
remove_selection_cache <- function(object) {
  a <- .analysis(object)
  if (!any(lengths(a$fit$execution$module_state))) return(object)
  .same_population(object,a$spec,BayesTools::bt_drop_module_cache(a$fit))
}

.sensitivity_settings <- function(max_posterior_samples = 256L, latent_samples = 512L,
                                  seed = 1L, integration_control = NULL) {
  if (!identical(max_posterior_samples, Inf)) {
    max_posterior_samples <- .bridge_count(max_posterior_samples, "max_posterior_samples")
    if (max_posterior_samples < 10L) .invalid("Use at least ten posterior samples.")
  }
  latent_samples <- .bridge_count(latent_samples, "latent_samples")
  if (latent_samples < 2L) .invalid("Use at least two latent samples.")
  if (!is.numeric(seed) || length(seed) != 1L || !is.null(dim(seed)) || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) .invalid("Use a nonnegative integer seed.")
  if (!is.null(integration_control)) {
    if (!is.list(integration_control) || !length(integration_control) ||
        is.null(names(integration_control)) || anyDuplicated(names(integration_control)) ||
        !all(names(integration_control) %in% names(formals(set_selection_likelihood_control)))) {
      .invalid("Supply the settings from set_selection_likelihood_control().")
    }
    integration_control <- do.call(set_selection_likelihood_control, integration_control)
  }
  list(max_posterior_samples = max_posterior_samples, latent_samples = latent_samples,
       seed = as.integer(seed), integration_control = integration_control)
}

# Normalize the context weights around their empirical mean. The delta
# method for both statistics includes uncertainty in this normalizer.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Sensitivity to conditioning on reporting context
#'
#' `.sensitivity()` compares the retained and integrated reporting laws
#' at fixed posterior draws for each connected block of a selection fit.
#'
#' @section Model and estimand of context reweighting:
#' Let \eqn{C\sim P} collect the retained Gaussian sources before selection.
#' Conditional on \eqn{C=c}, let \eqn{Z_e(c)} be the expectation of the publication
#' weight under the pre-selection outcome law for event \eqn{e}. Integrating
#' context before normalizing tilts its distribution to
#' \eqn{dQ/dP=W/E_P W} with \eqn{W(c)=\prod_e Z_e(c)}. Report the effective
#' sample fraction, total variation and interquartile range of \eqn{\log W}.
#'
#' @section Derivation:
#' 1. `.context_groups()` joins dependent rows and complete publication
#'    events. `.grouped_context()` and `.context_draws()` pass the model
#'    and draws to `BayesTools::bt_contributions()` and multiply the
#'    resulting coefficients by the transposed design. Redraw retained
#'    sources jointly. On the simple path use shares \eqn{b,h} from
#'    `.between_share()` and `.within_share()`. A shared \eqn{C_g\sim N(0,1)}
#'    adds \eqn{\tau_i\sqrt b C_g} to the mean, leaving variance
#'    \eqn{se_i^2+h\tau_i^2}. The shares are \eqn{(\rho,1-\rho)} for a
#'    cluster and \eqn{(1,0)} for a sole retained multivariate intercept.
#' 2. Sum each event log normalizer once without fitting powers. The
#'    conditional reporting law divides by \eqn{W(c)}, the integrated law
#'    by \eqn{E_P W}, giving the ratio above. Subtract the maximum, exponentiate
#'    and divide by the sample mean to get `w`. With bars for context averages,
#'    \deqn{E=\overline W^2/\overline{W^2}=1/\overline{w^2},\qquad T=\tfrac12\overline{|w-1|}.}
#' 3. For Monte Carlo errors, perturb the empirical distribution toward
#'    one draw. Differentiating the first ratio in both moments gives
#'    \eqn{2Ew-E^2 w^2} up to an additive constant. For the second, the
#'    normalizer contributes \eqn{-w\overline{w\,\mathrm{sign}(w-1)}/2}
#'    to \eqn{|w-1|/2} up to a constant. `se` divides each sample SD by
#'    \eqn{\sqrt n} for \eqn{n} contexts. These are first-order approximations
#'    with sign zero at a tie.
#' 4. `.sensitivity()` uses evenly spaced posterior rows and type 8 quantiles
#'    at \eqn{0.05,0.5,0.95}. Report median and maximum simulation errors.
#'    Constant weights give \eqn{E=1,T=0} and zero log spread.
#' 5. For the largest block median \eqn{T_*}, `.sensitivity_notify()` warns
#'    at \eqn{T_*\ge 0.10} and issues a message for \eqn{0.05<T_*<0.10}.
#'
#' @section What must not change:
#' Keep the fitted event rule, even for joint selection. Nonselection
#' draws contribute the constant case. Separate context simulation error
#' from error in numerically evaluating the event probabilities.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-introspection.R`
#' * `tests/testthat/test-maths-m1.R`
#'
#' @param log_mass Log reporting weights over fresh contexts.
#' @return Effective fraction, total variation, log IQR and two Monte Carlo errors.
#' @noRd
.context_distances <- function(log_mass) {
  w <- exp(log_mass - max(log_mass))
  w <- w / mean(w)
  ess <- 1 / mean(w^2)
  tv <- mean(abs(w - 1)) / 2
  se <- function(x) stats::sd(x) / sqrt(length(w))
  ess_se <- se(2 * ess * w - ess^2 * w^2)
  tv_se <- se((abs(w - 1) - w * mean(w * sign(w - 1))) / 2)
  c(ess_fraction = ess, total_variation = tv, log_weight_iqr = stats::IQR(log_mass, type = 8),
    ess_fraction_mcse = ess_se, total_variation_mcse = tv_se)
}

# An event cannot be split across diagnostics. Join its rows with the
# full dependency blocks, including shared effects that were conditioned on.
# See `.context_distances()` for the connected block definition.
.context_groups <- function(a) {
  groups <- if (a$multilevel) unname(split(seq_along(a$y), a$cluster)) else as.list(seq_along(a$y))
  plan <- a$selection
  if (is.null(plan)) return(groups)
  publications <- if (!is.null(plan$publication_groups)) split(seq_along(a$y), plan$publication_groups)
  label <- seq_along(a$y)
  for (rows in c(groups, a$mv$partition, publications, plan$partition)) {
    if (length(rows) < 2L) next
    joined <- unique(label[rows])
    label[label %in% joined] <- min(joined)
  }
  unname(split(seq_along(label), label))
}

.context_active <- function(a) {
  if (is.null(a$selection)) return(isTRUE(a$multilevel))
  any(a$selection$source_roles == "condition") || a$selection$roles[["sampling"]] == "condition"
}

# See `.context_distances()` for joint context weights.
.grouped_context <- function(a, rows, groups, settings, distances) {
  plan <- a$selection
  if (!is.null(settings$integration_control)) {
    # Diagnostic controls are local. Never replace the fitted normalization plan.
    a <- as.list.environment(a, all.names = TRUE)
    a$selection$control <- settings$integration_control
  }
  events <- lapply(groups, function(block) {
    which(vapply(plan$partition, function(indices) all(indices %in% block), logical(1)))
  })
  if (!all(lengths(events)) || sum(lengths(events)) != length(plan$partition)) {
    .invalid("Sensitivity blocks must contain complete publication events.")
  }
  n <- settings$latent_samples
  for (i in seq_along(rows)) {
    row <- rows[i]
    if (a$bias$kind[a$draws[row, "bias_indicator"]] != "selection") next
    draws <- a$draws[rep(row, n), , drop = FALSE]
    location <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
    frame <- .selection_frame(a, draws, location, .study_scales(a, draws), observed = FALSE)
    logs <- .selection_log_norm(a, draws, frame$location, frame$cov)
    if (!is.matrix(logs) || !identical(dim(logs), c(n, length(plan$partition)))) {
      .invalid("Publication normalizers must align with the simulated contexts and events.")
    }
    bad <- which(!is.finite(logs), arr.ind = TRUE)
    if (nrow(bad)) {
      stop(errorCondition("A context normalizer is not representable.",
        class = c("RoBMA_selection_sensitivity_normalizer_unavailable",
                  "RoBMA_selection_sensitivity_error", "simpleError"),
        reason = "nonfinite_normalizer", posterior_draw = row, latent_draw = bad[1L,1L],
        event = bad[1L,2L], log_mass = logs[bad], call = NULL))
    }
    for (j in seq_along(events)) {
      event <- events[[j]]
      distances[, i, j] <- .context_distances(rowSums(logs[, event, drop = FALSE]))
    }
  }
  distances
}

# See `.context_distances()` for the pre-selection sampling law.
.context_draws <- function(a, rows, groups, settings) {
  n <- settings$latent_samples
  blank <- c(ess_fraction = 1, total_variation = 0, log_weight_iqr = 0,
             ess_fraction_mcse = 0, total_variation_mcse = 0)
  distances <- array(rep(blank, length(rows) * length(groups)),
                     dim = c(length(blank), length(rows), length(groups)),
                     dimnames = list(names(blank), NULL, NULL))
  if (!.context_active(a)) return(distances)
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) before <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  kinds <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kinds))
    if (had_seed) assign(".Random.seed", before, .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv)
  })
  set.seed(settings$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  if (!is.null(a$selection)) return(.grouped_context(a, rows, groups, settings, distances))
  draws <- a$draws[rows, , drop = FALSE]
  mu <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  tau <- .study_scales(a, draws)
  within <- sqrt(sweep(.within(a, draws, tau)^2, 2L, a$se^2, "+"))
  between <- tau * sqrt(.between_share(a, draws))
  omega <- sprintf("omega[%d]", seq_len(length(a$bias$cuts) - 1L))
  for (i in seq_along(rows)) {
    if (a$bias$kind[draws[i, "bias_indicator"]] != "selection" || all(between[i, ] == 0)) next
    # Draw one context per cluster, shared by every row within the cluster.
    gamma <- matrix(stats::rnorm(n * length(groups)), nrow = n)
    mean <- sweep(gamma[, a$cluster, drop = FALSE], 2L, between[i, ], "*")
    mean <- sweep(mean, 2L, mu[i, ], "+")
    sd <- matrix(within[i, ], nrow = n, ncol = length(a$y), byrow = TRUE)
    selection <- draws[rep(i, n), omega, drop = FALSE]
    logs <- .selection_parts(a, selection, mean, sd, normalizer = TRUE)
    for (j in seq_along(groups)) {
      masses <- rowSums(logs[, groups[[j]], drop = FALSE])
      if (any(!is.finite(masses))) {
        stop(errorCondition("A context normalizer is not representable.",
          class = c("RoBMA_selection_sensitivity_normalizer_unavailable",
                    "RoBMA_selection_sensitivity_error", "simpleError"),
          reason = "nonfinite_normalizer", posterior_draw = rows[i],
          latent_draw = which(!is.finite(masses))[1L], event = j, log_mass = masses, call = NULL))
      }
      distances[, i, j] <- .context_distances(masses)
    }
  }
  distances
}

# See `.context_distances()` for summaries across posterior draws.
.sensitivity <- function(a, settings) {
  if (!.selected(a) || a$family != "normal") .invalid("A fitted Gaussian selection model is required.")
  if (is.null(a$selection) && !is.null(a$V) && any(a$V[row(a$V) != col(a$V)] != 0)) {
    .unsupported("Retained-context diagnostics for correlated sampling errors")
  }
  total <- nrow(a$draws)
  rows <- unique(round(seq(1, total, length.out = min(total, settings$max_posterior_samples))))
  groups <- .context_groups(a)
  distance <- .context_draws(a, rows, groups, settings)
  out <- data.frame(block = seq_along(groups),
                    rows = vapply(groups, paste, "", collapse = ","), n_estimates = lengths(groups))
  for (key in c("ess_fraction", "total_variation", "log_weight_iqr")) {
    values <- vapply(seq_along(groups), function(j) {
      stats::quantile(distance[key, , j], c(.05, .5, .95), names = FALSE, type = 8L)
    }, numeric(3))
    out[paste0(key, c("_q05", "_median", "_q95"))] <- as.data.frame(t(values))
  }
  for (key in c("ess_fraction_mcse", "total_variation_mcse")) {
    out[[paste0(key, "_median")]] <- vapply(seq_along(groups), function(j) stats::median(distance[key, , j]), 0)
    out[[paste0(key, "_max")]] <- vapply(seq_along(groups), function(j) max(distance[key, , j]), 0)
  }
  # Independent CDFs are analytic. The joint evaluator checks convergence
  # internally and does not report a numerical error per retained event.
  error <- if (!is.null(a$selection) && .context_active(a)) NA_real_ else 0
  out$integration_relative_mcse_max <- error
  out$integration_relative_quadrature_error_max <- error
  out$posterior_samples <- length(rows)
  out$total_posterior_samples <- total
  out$latent_samples <- settings$latent_samples
  branches <- a$bias$branches[a$bias$kind == "selection"]
  models <- lapply(branches, function(x) if (is.null(x$model)) selection_model() else x$model)
  model <- models[[1L]]
  if (length(models) > 1L) model$branches <- models
  integrate <- function(model) {
    model$estimate_random_effects <- model$other_random_effects <- model$known_sampling_variance <- "integrate"
    model
  }
  reference <- integrate(model)
  if (length(models) > 1L) reference$branches <- lapply(models, integrate)
  plan <- a$selection
  roles <- if (is.null(plan)) {
    list(random = if (a$multilevel) list(cluster = list(retained = TRUE)) else list(),
         sampling = NULL)
  } else {
    list(random = lapply(plan$source_roles, function(mode) list(retained = mode == "condition")),
         sampling = list(retained = plan$roles[["sampling"]] == "condition"))
  }
  control <- if (is.null(settings$integration_control)) plan$control else settings$integration_control
  target <- list(comparison = "retained_context_reweighting", applicable = .context_active(a),
                 fitted = model, reference = reference, row_blocks = groups,
                 source_roles = roles, publication_groups = plan$publication_groups,
                 likelihood_unit = "connected_source_and_publication_event", integration_control = control)
  structure(out, class = c("selection_sensitivity_diagnostics", "data.frame"),
            settings = settings, target = target)
}

# See `.context_distances()` for notification thresholds.
.sensitivity_notify <- function(result) {
  if (inherits(result, "error")) stop(result)
  value <- max(result$total_variation_median)
  note <- sprintf("Selection conditioning changes the context distribution by up to %.1f%% median total variation.", 100 * value)
  if (value >= .10) {
    warning(warningCondition(note, class = c("RoBMA_selection_sensitivity_warning", "simpleWarning"),
      maximum_total_variation = value, threshold = .10, comparison = "retained_context_reweighting", call = NULL))
  } else if (value > .05) message(note)
  result
}

#' @title Assess sensitivity to selection conditioning
#'
#' @description For a fitted Gaussian selection model, quantify how integrating
#' retained Gaussian sources before normalization would reweight their
#' pre-selection distribution.
#'
#' @details The sensitivity calculation draws fresh values from the
#' pre-selection distribution of each retained Gaussian source. Connected
#' groups share the same source draws. Each normalization event contributes
#' once to its connected block, preserving its fitted publication rule. The
#' resulting weights \eqn{W} give the ratio of reporting laws up to
#' normalization. The reported effective sample fraction is
#' \eqn{E(W)^2/E(W^2)}. Total variation is half the mean absolute deviation of
#' the normalized weights from one. The effective sample fraction describes the
#' simulated contexts at a given posterior draw. It is distinct from the MCMC
#' effective sample size. The diagnostic also reports the interquartile range
#' of log weights and conditional Monte Carlo uncertainty. Non-selection draws
#' contribute a fraction of one and zero distance and spread. With no retained
#' context, reweighting is constant and the comparison is marked inapplicable.
#' The comparison holds the reporting rule fixed. It cannot identify the
#' correct rule or explore parameter regions absent from the fitted posterior.
#' Increasing the simulation budgets reduces Monte Carlo uncertainty separately
#' from the numerical integration of each event probability.
#'
#' The largest block median of total variation gives a message above 0.05 and
#' below 0.10. At 0.10 or above it signals
#' `RoBMA_selection_sensitivity_warning`. A nonfinite log normalizer raises
#' `RoBMA_selection_sensitivity_normalizer_unavailable`. A stored comparison is
#' reused on request and recalculated after extension with its saved settings.
#'
#' Calls without simulation settings reuse a stored comparison. With explicit
#' settings, a different request computes a fresh result. Use
#' `add_selection_sensitivity_diagnostics()` to store it. An extension with
#' `recompute = "all"` refreshes the comparison. If that computation fails, the
#' stored error is raised on retrieval. With `recompute = "drop"` the comparison
#' is discarded.
#'
#' @param object A fitted Gaussian selection model.
#'
#' @param max_posterior_samples Maximum number of evenly spaced posterior rows.
#' Use an integer of at least ten, or \code{Inf} to use every row.
#'
#' @param latent_samples Number of fresh pre-selection contexts per evaluated
#' posterior row. Supply an integer of at least two.
#'
#' @param seed Nonnegative integer simulation seed. The caller's RNG state is
#' restored.
#'
#' @param integration_control Optional settings from
#' [set_selection_likelihood_control()]. Independent Gaussian event probabilities
#' use analytic normal CDFs. Joint evaluations use the fitted controls unless
#' overridden.
#'
#' @param ... Simulation and integration settings for the diagnostic.
#'
#' @return A `selection_sensitivity_diagnostics` data frame with one row per
#' connected block. The columns `block`, `rows` (comma-separated indices) and
#' `n_estimates` identify it. The suffixes `_q05`, `_median` and `_q95` give
#' type 8 quantiles of `ess_fraction`, `total_variation` and `log_weight_iqr`
#' over the evaluated posterior draws. The first two statistics also have
#' `_mcse_median` and `_mcse_max` columns. `integration_relative_mcse_max` and
#' `integration_relative_quadrature_error_max` are missing for active
#' comparisons using the joint evaluator and zero otherwise. Neither bounds the
#' error of the product. The counts `posterior_samples`,
#' `total_posterior_samples` and `latent_samples` distinguish evaluated rows,
#' available rows and contexts per evaluated row. The `settings` attribute
#' records the request. The `target` attribute records the fitted and fully
#' integrated reference specifications, applicability, source roles,
#' publication groups, row blocks and integration settings. The add function
#' returns the analysis with the comparison attached.
#'
#' @seealso [selection_model()], [set_selection_likelihood_control()]
#' @order 1
#' @rdname selection_sensitivity_diagnostics
selection_sensitivity_diagnostics <- function(object, max_posterior_samples = 256L,
                                              latent_samples = 512L, seed = 1L, integration_control = NULL) {
  a <- .analysis(object)
  stored <- a$results[["selection_sensitivity"]]
  if (!is.null(stored) && missing(max_posterior_samples) && missing(latent_samples) &&
      missing(seed) && missing(integration_control)) return(.sensitivity_notify(stored))
  settings <- .sensitivity_settings(max_posterior_samples, latent_samples, seed, integration_control)
  if (!identical(settings, attr(stored, "settings"))) stored <- .sensitivity(a, settings)
  .sensitivity_notify(stored)
}

#' @rdname selection_sensitivity_diagnostics
#' @order 2
add_selection_sensitivity_diagnostics <- function(object, ...) {
  a <- .analysis(object)
  result <- .sensitivity(a, .sensitivity_settings(...))
  .with_result(object, "selection_sensitivity", .sensitivity_notify(result))
}

.refresh_sensitivity <- function(fresh, stored) {
  settings <- attr(stored, "settings")
  result <- tryCatch(.sensitivity(.analysis(fresh), settings),
                     error = function(e) structure(e, settings = settings))
  .with_result(fresh, "selection_sensitivity", result)
}
