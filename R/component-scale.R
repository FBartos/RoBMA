# Freeze ownership before fitting. Component labels may contain spaces.
# Only normalized IDs, never a user-supplied expression, become JAGS nodes.
.component_scale_components <- function(mv, formula, averaged) {
  blocks <- names(mv$blocks)
  if (!length(blocks)) .invalid("A component scale needs a random formula.")
  if (!is.list(formula) || !length(formula) || is.null(names(formula)) || anyNA(names(formula)) ||
      anyDuplicated(names(formula)) || any(!nzchar(names(formula))) ||
      !all(vapply(formula, function(f) inherits(f, "formula") && length(f) == 2L, logical(1)))) {
    .invalid("Supply a named list of one-sided scale formulas.")
  }
  owners <- mv$component_plan$owners
  if (is.null(owners)) owners <- if (isTRUE(mv$independent)) seq_along(blocks) else rep(1L, length(blocks))
  labels <- vapply(seq_along(blocks), function(i) {
    columns <- mv$prediction_groups[[blocks[i]]]$columns
    if (length(columns)) columns[[length(columns)]] else blocks[[i]]
  }, "")
  assigned <- integer(length(blocks))
  roots <- list()
  insert <- function(label, covered, target = NULL) {
    if (any(assigned[covered] != 0L)) .invalid(paste("Overlapping scale declarations for", label))
    suffix <- gsub("[^A-Za-z0-9_]+", "_", label)
    suffix <- sub("_+$", "", sub("^_+", "", suffix))
    if (!nzchar(suffix) || suffix %in% names(roots)) .invalid("Scale names must have distinct normalized IDs.")
    roots[[suffix]] <<- list(label = label, id = paste0("tau_", suffix),
                             node = paste0("componentSpread", length(roots) + 1L),
                             prefix = paste0("scale:", suffix, ":"),
                             blocks = blocks[covered], target = target, targeted = !is.null(target))
    assigned[covered] <<- length(roots)
  }
  for (name in names(formula)) {
    j <- match(name, paste("component", unique(owners)))
    if (!is.na(j)) {
      insert(name, which(owners == unique(owners)[j]), name)
    } else {
      hit <- which(blocks == name)
      if (!length(hit)) hit <- which(labels == name)
      if (length(hit) != 1L) .invalid(paste("Unknown or ambiguous scale component:", name))
      if (averaged && sum(owners == owners[hit]) > 1L) {
        .invalid("Give nested blocks separate random formulas before averaging their distinct scales.")
      }
      insert(blocks[hit], hit, name)
    }
  }
  # A partially overridden nested formula leaves independent SDs on
  # its remaining blocks. A completely untouched formula keeps its split.
  for (j in unique(owners)) {
    group <- which(owners == j)
    unbound <- group[assigned[group] == 0L]
    if (!length(unbound)) next
    if (length(unbound) > 1L && length(unbound) == length(group)) {
      insert(paste("component", j), unbound)
    } else for (i in unbound) insert(blocks[i], i)
  }
  list(roots = roots, block_root = assigned)
}

.component_scale_priors <- function(input, names, key) {
  if (is.null(input)) return(list())
  if (!is.list(input) || inherits(input, "bt_law") || is.null(names(input)) ||
      anyDuplicated(names(input)) || !setequal(names(input), names) ||
      !all(vapply(input, function(x) is.list(x) && !inherits(x, "bt_law") &&
                  (!length(x) || (!is.null(names(x)) && !anyDuplicated(names(x)))), logical(1)))) {
    .invalid(paste0("'", key, "' names must exactly match 'scale', with one prior list per component."))
  }
  input
}

# Reuse the coefficient covariance declared by each block. A common
# allocation across distinct SD roots no longer exists. Within one root,
# a variance split acts once: on the JAGS kernel, or on the R block SD.
.component_scale_kernels <- function(mv, roots, block_root) {
  blocks <- names(mv$blocks)
  previous <- mv$component_plan
  if (length(previous$laws) && any(startsWith(names(previous$laws), "allocation"))) {
    .unsupported("A cross-component variance allocation combined with separate scale predictors")
  }
  shares <- paths <- ids <- setNames(vector("list", length(blocks)), blocks)
  laws <- expressions <- graph <- list()
  owner <- integer()
  for (j in seq_along(roots)) {
    keys <- roots[[j]]$blocks
    split <- .split_variance(keys, NULL, paste0("scaleRoot", j))
    laws <- c(laws, split$laws)
    shares[keys] <- split$values
    for (key in keys) paths[[key]] <- list(split$children[[key]])
  }
  for (j in seq_along(blocks)) {
    plan <- if (is.null(mv$components)) mv$structure else mv$components[[j]]
    if (is.null(plan)) {
      terms <- list(1)
    } else {
      mapped <- previous$ids[[j]]
      if (!length(mapped)) mapped <- setNames(names(plan$laws), names(plan$laws))
      ids[j] <- list(mapped)
      laws <- c(laws, setNames(plan$laws, unname(mapped)))
      substitutions <- lapply(mapped, as.name)
      terms <- lapply(plan$expressions, function(expr) do.call("substitute", list(expr, substitutions)))
    }
    for (term in terms) {
      expressions[[length(expressions) + 1L]] <- term
      graph[[length(graph) + 1L]] <- substitute(a * b, list(a = shares[[j]], b = term))
      owner <- c(owner, j)
    }
  }
  if (length(owner) != length(mv$kernel) || anyDuplicated(names(laws))) {
    .invalid("Component scales require one declared owner per covariance kernel.")
  }
  mv$expr <- vapply(graph, function(x) paste(deparse(x, width.cutoff = 500L, control = "keepNA"), collapse = " "), "")
  mv$component_plan <- list(laws = laws, shares = shares, owners = block_root,
                            ids = ids, kernels = mv$kernel, expressions = expressions, paths = paths)
  mv$owner <- owner
  mv
}

.component_scale_plan <- function(mv, formula, data, get_arg, standardize, contrast, averaged,
                                  multiplier, base_sd, base_null) {
  ownership <- .component_scale_components(mv, formula, averaged)
  roots <- ownership$roots
  alt <- .component_scale_priors(get_arg("prior_scale"), names(formula), "prior_scale")
  off <- .component_scale_priors(get_arg("prior_scale_null"), names(formula), "prior_scale_null")
  if (!is.null(get_arg("prior_heterogeneity_allocation")) ||
      !is.null(get_arg("prior_heterogeneity_allocation_null"))) {
    .invalid("Separate scale predictors do not have a common variance-allocation prior.")
  }
  sentinel <- new.env(parent = emptyenv())
  supplied <- get_arg("prior_heterogeneity", sentinel)
  disabled <- is.null(supplied) || identical(supplied, FALSE)
  enabled <- !disabled && !identical(supplied, sentinel)
  claimed <- logical(length(roots))
  priors <- nulls <- list()
  group <- character()
  for (j in seq_along(roots)) {
    root <- roots[[j]]
    input <- if (root$targeted) alt[[root$target]] else list()
    exclude <- if (root$targeted) off[[root$target]] else list()
    if ("intercept" %in% names(exclude)) {
      .invalid("Use prior_heterogeneity_null to control each component's SD inclusion.")
    }
    claimed[j] <- "intercept" %in% names(input)
    intercept <- if (claimed[j]) input$intercept else base_sd
    input$intercept <- NULL
    if (disabled && averaged) {
      intercept <- prior("point", list(0))
    } else {
      if (claimed[j]) intercept <- .scale_intercept(intercept, multiplier)
      if (!inherits(intercept, "bt_law") || inherits(intercept, "structured_law") ||
          inherits(intercept, "bt_dirichlet") || intercept$lower < 0 || !is.null(intercept$contrast)) {
        .invalid(paste("Supply a nonnegative scalar SD prior or an intercept for", root$label))
      }
      if (averaged && !is.null(base_sd)) intercept$weight <- base_sd$weight
    }
    if (averaged && !disabled && !is.null(base_null)) {
      if (base_null$distribution != "point" || base_null$lower != 0) {
        .invalid("A component scale null must have zero variance.")
      }
      nulls[[root$id]] <- base_null
    }
    slope_inputs <- function(key, default = NULL) {
      if (key == "prior_scale") input else if (key == "prior_scale_null") exclude else default
    }
    f <- if (root$targeted) formula[[root$target]] else ~1
    plan <- .scale_plan(f, data, multiplier, slope_inputs, standardize, contrast, averaged,
                        prefix = paste0("log_", root$id))
    root$design <- plan$design
    root$ids <- root$design$ids[-1L]
    root$groups <- if (length(root$ids)) paste0(root$prefix, root$design$terms[-1L]) else character()
    roots[[j]] <- root
    priors[[root$id]] <- intercept
    priors <- c(priors, plan$priors)
    group <- c(group, root$id, root$groups)
    nulls <- c(nulls, plan$nulls)
  }
  if (!averaged && enabled && all(claimed)) {
    stop(errorCondition("All component SD intercepts are supplied. Omit prior_heterogeneity.",
                        class = c("RoBMA_prior_intercept_conflict", "RoBMA_input_error"), call = NULL))
  }
  mv <- .component_scale_kernels(mv, roots, ownership$block_root)
  priors <- c(priors, mv$component_plan$laws)
  group <- c(group, names(mv$component_plan$laws))
  if (anyDuplicated(names(priors))) .invalid("Two scale components share a parameter name.")
  list(roots = roots, block_root = ownership$block_root, kernel_root = ownership$block_root[mv$owner],
       priors = priors, nulls = nulls, group = setNames(group, names(priors)), mv = mv)
}

.component_scales <- function(a, draws, newdata = NULL) {
  roots <- BayesTools::bt_component_scales(a$model, draws, if (!isTRUE(newdata)) newdata)
  shares <- .mv_shares(a, draws)
  matrices <- lapply(seq_along(a$component_scale$block_root), function(i) {
    values <- roots[[a$component_scale$block_root[i]]] * sqrt(shares[, i])
    if (isTRUE(newdata)) matrix(rowMeans(values), ncol = 1L) else values
  })
  setNames(matrices, names(a$mv$blocks))
}

# Distinguish the printed root, slope selector and sampled coordinate
# names of each separately fitted scale formula.
.scale_reference <- function(a, label) {
  for (root in a$component_scale$roots) {
    suffix <- sub("^tau_", "", root$id)
    for (term in unique(root$design$terms)) {
      intercept <- term == "intercept"
      key <- if (intercept) root$id else paste0(root$prefix, term)
      display <- if (intercept) "exp(intercept)" else term
      id <- paste0("log_", root$id, "_", term)
      aliases <- c(id, key, paste0(root$label, ": ", display), paste0(suffix, ":", term),
                   paste0("(log_", root$id, ") ", term), if (intercept) paste0(root$label, ": tau"))
      if (label %in% aliases) {
        logged <- intercept && label %in% c(id, paste0("(log_", root$id, ") intercept"))
        return(list(root = root, key = if (logged) id else key, term = term, logged = logged))
      }
    }
  }
  NULL
}

.component_scale_display <- function(a, standardized) {
  result <- list()
  for (root in a$component_scale$roots) {
    d <- root$design
    Z <- a$draws[, c(root$id, root$ids), drop = FALSE]
    sd <- Z[, 1L]
    Z[, 1L] <- 0
    if (!standardized) Z <- Z %*% t(bt_basis(d))
    Z[sd == 0, 1L] <- 0
    Z[, 1L] <- sd * exp(Z[, 1L])
    if (any(!is.finite(Z))) .invalid("Request standardized component scales at the fitted reference.")
    for (term in unique(d$terms)) {
      key <- if (term == "intercept") root$id else paste0(root$prefix, term)
      W <- .term_matrix(a, term, standardized = TRUE, d = d)
      values <- Z %*% t(W)
      label <- if (term == "intercept") "exp(intercept)" else rownames(W)
      labels <- paste0(root$label, ": ", label)
      result[[key]] <- list(values = values, labels = labels, event = a$events[, key], section = "scale")
    }
  }
  result
}
