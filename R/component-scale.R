# Freeze ownership before fitting. Component labels may contain spaces.
# Only normalized IDs, never a user-supplied expression, become JAGS nodes.
.scale_descriptor <- function(label, index, blocks, target = NULL) {
  suffix <- gsub("[^A-Za-z0-9_]+", "_", label)
  suffix <- sub("_+$", "", sub("^_+", "", suffix))
  if (!nzchar(suffix)) .invalid("Use a scale name with letters or digits.")
  list(label = label, id = paste0("tau_", suffix), node = paste0("componentSpread", index),
       prefix = paste0("scale:", suffix, ":"), blocks = blocks,
       target = target, targeted = !is.null(target))
}

# See `.component_scales()` for ownership of the SD predictors.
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
    root <- .scale_descriptor(label, length(roots) + 1L, blocks[covered], target)
    suffix <- sub("^tau_", "", root$id)
    if (suffix %in% names(roots)) .invalid("Scale names must have distinct normalized IDs.")
    roots[[suffix]] <<- root
    assigned[covered] <<- length(roots)
  }
  for (name in names(formula)) {
    j <- match(name, mv$component_names)
    if (is.na(j)) j <- match(name, paste("component", unique(owners)))
    if (!is.na(j)) {
      lbl_use <- if (length(mv$component_names) >= j) mv$component_names[j] else name
      insert(lbl_use, which(owners == unique(owners)[j]), name)
    } else {
      canon_blks <- .component_labels(mv, blocks)
      hit <- which(blocks == name | canon_blks == name)
      if (!length(hit)) hit <- which(labels == name)
      if (length(hit) != 1L) .invalid(paste("Unknown or ambiguous scale component:", name))
      if (averaged && sum(owners == owners[hit]) > 1L) {
        .invalid("Give nested blocks separate random formulas before averaging their distinct scales.")
      }
      insert(canon_blks[hit], hit, name)
    }
  }
  # A partially overridden nested formula leaves independent SDs on
  # its remaining blocks. A completely untouched formula keeps its split.
  canon_blks <- .component_labels(mv, blocks)
  for (j in unique(owners)) {
    group <- which(owners == j)
    unbound <- group[assigned[group] == 0L]
    if (!length(unbound)) next
    if (length(unbound) > 1L && length(unbound) == length(group)) {
      label <- if (length(mv$component_names)) mv$component_names[j] else paste("component", j)
      insert(label, unbound)
    } else for (i in unbound) insert(canon_blks[i], i)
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
# See `.component_scales()` for the two equivalent placements of the variance share.
.component_scale_kernels <- function(mv, roots, block_root) {
  blocks <- names(mv$blocks)
  previous <- mv$component_plan
  declared <- startsWith(as.character(names(previous$laws)), "allocation")
  allocated <- vapply(roots, function(root) isTRUE(root$allocated), NA)
  if (any(declared) && !any(allocated)) {
    .unsupported("A cross-component variance allocation combined with separate scale predictors")
  }
  shares <- paths <- ids <- setNames(vector("list", length(blocks)), blocks)
  laws <- if (any(allocated)) previous$laws[declared] else list()
  expressions <- graph <- list()
  owner <- integer()
  for (j in seq_along(roots)) {
    keys <- roots[[j]]$blocks
    if (allocated[j]) {
      shares[keys] <- previous$shares[keys]
      paths[keys] <- previous$paths[keys]
      next
    }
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
      if (!is.null(plan$axis_ids)) {
        fields <- names(plan$laws)
        mapped <- setNames(fields, fields)
        other <- setdiff(fields, plan$axis_ids)
        if (length(other) && length(previous$ids[[j]])) mapped[other] <- previous$ids[[j]][other]
      } else if (!length(mapped)) mapped <- setNames(names(plan$laws), names(plan$laws))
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
                            ids = ids, kernels = mv$kernel, expressions = expressions, paths = paths,
                            gates = if (any(allocated)) previous$gates)
  mv$owner <- owner
  mv
}

# An explicit block SD replaces the inherited default, including one
# inherited through covariance. A local covariance is itself a complete
# replacement of the default covariance, irrespective of its SD field.
# See `.explicit_scale_plan()` for prior inheritance.
.explicit_sd_laws <- function(mv) {
  settings <- mv$settings
  if (!inherits(settings, "bt_random") || length(settings$allocation) && is.null(mv$roots)) {
    .invalid("Independent SD priors require an unallocated prior_random specification.")
  }
  keys <- names(mv$blocks)
  roots <- mv$roots
  if (is.null(roots)) roots <- lapply(keys, function(key) list(label = key, blocks = key, allocated = FALSE))
  names(roots) <- vapply(roots, `[[`, "", "label")
  nodes <- settings$allocation
  if (inherits(nodes, "bt_allocation")) nodes <- list(nodes)
  within <- function(key) {
    found <- Filter(function(node) node$target == "sd_component" && identical(unname(node$terms), key), nodes)
    if (length(found) && length(settings$blocks[[key]]$terms)) .invalid(paste("The coefficients of random block", key, "have both an allocation and SD priors."))
    if (length(found)) found[[1L]]$sd
  }
  if (!length(keys)) .invalid("An explicit SD prior needs at least one random block.")
  if (!is.null(settings$covariance) && !inherits(settings$covariance, "bt_random_covariance")) {
    .invalid("Supply a random_covariance declaration for the covariance default.")
  }
  law_of <- function(local, key) {
    split <- .split_spike(local)
    local <- split$law
    if (!inherits(local, "bt_law") || inherits(local, "structured_law") ||
        inherits(local, "bt_dirichlet") || !is.null(local$contrast) || local$lower < 0 ||
        !is.null(attr(local, "multiply_by", exact = TRUE))) {
      .invalid(paste("Use a nonnegative scalar SD law for", key))
    }
    split
  }
  split <- lapply(roots, function(root) {
    key <- root$label
    if (root$allocated) {
      local <- if (is.null(root$sd)) settings[["sd"]] else root$sd
      if (is.null(local)) .invalid(paste("Missing SD for the variance allocation", key))
      return(law_of(local, paste("the variance allocation", key)))
    }
    config <- settings$blocks[[key]]
    if (!is.null(config$sd_source)) .unsupported("A custom SD source in an independent random block")
    local <- config[["sd"]]
    if (!is.null(within(key))) {
      if (!is.null(local) || !is.null(config$covariance[["sd"]])) .invalid("A coefficient split already has an SD.")
      local <- within(key)
    }
    local_cov <- config$covariance[["sd"]]
    if (!is.null(local) && !is.null(local_cov)) {
      .invalid(paste("The same random block declares both sd and covariance$sd:", key))
    }
    if (is.null(local)) local <- local_cov
    if (is.null(local)) {
      inherited <- if (is.null(config$covariance)) settings$covariance[["sd"]]
      if (!is.null(inherited) && !is.null(settings[["sd"]])) {
        .invalid(paste("Conflicting SD defaults apply to random block", key))
      }
      local <- if (is.null(inherited)) settings[["sd"]] else inherited
    }
    # The SD priors of single coefficients replace that of the block.
    axes <- lapply(config$terms, function(law) {
      law_of(if (inherits(law, "bt_random_block")) law[["sd"]] else law, paste("the coefficients of random block", key))
    })
    if (is.null(local) && !length(axes)) {
      .invalid(paste("Missing SD for random block", key,
                     "in a complete prior_random declaration. Supply its SD or a global default."))
    }
    common <- if (!is.null(local)) law_of(local, paste("random block", key))
    shape <- .block_shape(mv, match(key, keys))
    if (length(axes) && !.heterogeneous_axes(shape)) {
      if (length(.sd_labels(shape)) > 1L) .invalid(paste("The coefficients of random block", key, "have one common SD. Supply it as 'sd'."))
      return(.coefficient_laws(shape, common, axes, key)[[1L]])
    }
    c(common, list(axes = axes))
  })
  list(roots = roots, laws = lapply(split, `[[`, "law"), axes = lapply(split, `[[`, "axes"),
       nulls = Filter(Negate(is.null), lapply(split, `[[`, "null")))
}

.block_shape <- function(mv, i) if (is.null(mv$components)) mv$structure else mv$components[[i]]

# The SD laws of the coefficients of a block. A term with several columns, such
# as a factor, has the same law for each of them that does not have its own.
# See `.explicit_scale_plan()` for the laws of individual SD units.
.coefficient_laws <- function(shape, law, axes, key) {
  labels <- .sd_labels(shape)
  terms <- if (shape$type %in% c("hcs", "har")) rep(sub("\\[.*$", "", labels[1L]), length(labels)) else
    if (is.null(shape$design)) labels else shape$design$terms[.sd_columns(shape)]
  laws <- rep(list(law), length(labels))
  unknown <- setdiff(names(axes), c(labels, terms))
  if (length(axes) && (is.null(names(axes)) || anyDuplicated(names(axes))) || length(unknown)) {
    .invalid(paste0("Name the SD priors of the coefficients of random block ", key, " by ",
                    paste(unique(c(terms, labels)), collapse = ", "), "."))
  }
  for (name in names(axes)[order(!names(axes) %in% terms)]) laws[if (name %in% terms) terms == name else labels == name] <- list(axes[[name]])
  missing <- vapply(laws, is.null, NA)
  if (any(missing)) .invalid(paste0("Missing SD for ", paste(labels[missing], collapse = ", "), " of random block ", key, "."))
  laws
}

# Each homogeneous block draws its own SD. Reusing the same law does not
# couple the draws and does not create an allocation or inclusion gate.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independently specified random-effect scales
#'
#' Builds the scale part of a multivariate random specification and
#' its kernel weights for `.component_scales()`.
#'
#' @section Model and estimand of explicit SD priors:
#' A homogeneous block has a single SD. For a heterogeneous block with
#' \eqn{p} independent SD units draw \eqn{s_j\sim F_j} independently, except
#' where an allocation supplies the scales. For unit map \eqn{h} and
#' coefficient correlation \eqn{R}, set \eqn{G_{ij}=s_{h(i)}s_{h(j)}R_{ij}}.
#' Given these parameters, coefficients stacked by group are jointly
#' normal with covariance \eqn{K\otimes G}, where \eqn{K} is the group
#' covariance after scaling (identity for independent groups).
#'
#' @section Derivation:
#' 1. `.explicit_sd_laws()` resolves a local block or covariance SD
#'    before inherited defaults. `.coefficient_laws()` applies term
#'    overrides then individual labels. Repeated laws have separate draws.
#' 2. For independent axes `.independent_axis_plan()` factors out
#'    \eqn{t=\sqrt{\sum_j s_j^2/p}}. It expands `axis` through `sd_index`,
#'    giving multipliers \eqn{m_i=s_{h(i)}/t} so that
#'    \deqn{G_{ij}=t^2 m_i m_j R_{ij}.}
#' 3. Store \eqn{m_i m_j R_{ij}} in `expressions` for each kernel pair.
#'    At the zero vector use one as the divisor, keeping all multipliers
#'    and the resulting covariance zero.
#'
#' @section What must not change:
#' Count SD units once. The RMS is derived and has no additional prior.
#' No automatic inclusion gates enter an explicit plan.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-explicit-sd.R`
#' * `tests/testthat/test-coefficient-coding.R`
#'
#' @param mv Multivariate specification.
#' @param data Retained predictors.
#' @param get_arg Argument accessor.
#' @param standardize,contrast Design settings.
#' @param averaged Whether model averaging was requested.
#' @return SD roots, block and kernel owners, prior laws and covariance plan.
#' @noRd
.explicit_scale_plan <- function(mv, data, get_arg, standardize, contrast, averaged) {
  if (averaged) {
    .invalid("A complete prior_random SD specification cannot acquire automatic model-averaging gates.")
  }
  if (!is.null(get_arg("scale")) || !is.null(get_arg("prior_scale")) ||
      !is.null(get_arg("prior_scale_null"))) {
    .invalid("A complete prior_random specification already owns the block scales. Omit scale predictors.")
  }
  if (!is.null(get_arg("prior_heterogeneity_allocation")) ||
      !is.null(get_arg("prior_heterogeneity_allocation_null"))) {
    .invalid("Independent SD priors cannot be combined with a common variance-allocation prior.")
  }
  declared <- .explicit_sd_laws(mv)
  spikes <- declared$nulls
  laws <- declared$laws
  keys <- names(mv$blocks)
  split <- unlist(lapply(if (inherits(mv$settings$allocation, "bt_allocation")) list(mv$settings$allocation) else mv$settings$allocation,
                         function(node) if (node$target == "sd_component") node$terms))
  roots <- list()
  priors <- nulls <- list()
  for (j in seq_along(laws)) {
    key <- names(laws)[j]
    owned <- declared$roots[[j]]$blocks
    root <- .scale_descriptor(key, j, owned)
    root$allocated <- declared$roots[[j]]$allocated
    if (root$allocated && root$id == "tau_total") .invalid(paste0("'tau_total' is the SD of all random effects. Choose another name for the allocation '", key, "'."))
    i <- if (!root$allocated) match(key, keys)
    shape <- if (!is.null(i)) .block_shape(mv, i)
    axes <- declared$axes[[j]]
    if (.heterogeneous_axes(shape) && !key %in% split) {
      if (!is.null(spikes[[key]]) || any(!vapply(axes, function(axis) is.null(axis$null), NA))) {
        .unsupported("A spike in the prior of a random effect with several SDs")
      }
      shape <- .independent_axis_plan(shape, .coefficient_laws(shape, laws[[j]], lapply(axes, `[[`, "law"), key), j)
      root$axis_ids <- shape$axis_ids
      root$id <- root$axis_ids[1L]
      if (is.null(mv$components)) mv$structure <- shape else mv$components[[i]] <- shape
    }
    if (root$id %in% names(priors)) .invalid("Use distinct normalized names for random blocks.")
    root$design <- bt_design(~1, data, prefix = paste0("log_", root$id), scale = FALSE)
    root$original <- .original_record(root$design, data)
    root$ids <- root$groups <- character()
    roots[[sub("^tau_", "", root$id)]] <- root
    if (!length(root$axis_ids)) priors[[root$id]] <- laws[[j]]
    nulls[[root$id]] <- spikes[[key]]
  }
  block_root <- vapply(keys, function(key) which(vapply(declared$roots, function(root) key %in% root$blocks, NA)), 0L, USE.NAMES = FALSE)
  mv <- .component_scale_kernels(mv, roots, block_root)
  priors <- c(priors, mv$component_plan$laws)
  if (anyDuplicated(names(priors))) .invalid("Random block SDs overlap covariance coordinates.")
  list(roots = roots, block_root = block_root, kernel_root = block_root[mv$owner],
       priors = priors, nulls = nulls, group = setNames(names(priors), names(priors)),
       explicit = TRUE, mv = mv)
}

# See `.component_scales()` for the log-SD regressions and their gates.
.component_scale_plan <- function(mv, formula, data, get_arg, standardize, contrast, averaged,
                                  multiplier, base_sd, base_null, frames) {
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
  common_prior <- !identical(supplied, sentinel) || !identical(get_arg("prior_heterogeneity_null", sentinel), sentinel)
  enabled <- !disabled && !identical(supplied, sentinel) &&
    (!inherits(supplied,"bt_random") || !is.null(mv$root))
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
    # A stated intercept is the whole prior, as with one scale formula.
    null <- if (!claimed[j] || common_prior) base_null
    if (claimed[j] && !averaged) {
      split <- .split_spike(intercept)
      intercept <- split$law
      null <- split$null
    }
    input$intercept <- NULL
    if (disabled && averaged) {
      intercept <- prior("point", list(0))
    } else {
      if (claimed[j]) intercept <- .scale_intercept(intercept, multiplier)
      if (!inherits(intercept, "bt_law") || inherits(intercept, "structured_law") ||
          inherits(intercept, "bt_dirichlet") || intercept$lower < 0 || !is.null(intercept$contrast)) {
        .invalid(paste("Supply a nonnegative scalar SD prior or an intercept for", root$label))
      }
      if (averaged && !is.null(base_sd) && enabled) {
        # An explicit global slab supplies the common inclusion odds.
        # A generated default must never erase the local declaration.
        intercept$weight <- base_sd$weight
      }
    }
    # Disabling the common prior does not change a prior declared for this block.
    local <- claimed[j] && !averaged
    if ((local || !disabled) && !is.null(null)) {
      if (null$distribution != "point" || null$lower != 0) {
        .invalid("A component scale null must have zero variance.")
      }
      nulls[[root$id]] <- null
    }
    slope_inputs <- function(key, default = NULL) {
      if (key %in% c("formula_parsing","prior_informed_field")) return(get_arg(key, default))
      if (key == "prior_scale") input else if (key == "prior_scale_null") exclude else default
    }
    f <- if (root$targeted) formula[[root$target]] else ~1
    source <- if (root$targeted) frames[[root$target]] else data
    plan <- .scale_plan(f, source, multiplier, slope_inputs, standardize, contrast, averaged,
                        prefix = paste0("log_", root$id))
    root$design <- plan$design
    root$original <- plan$original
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scale multipliers of multivariate random blocks
#'
#' Used by likelihood, prediction and diagnostic covariance calculations.
#'
#' @section Model and estimand of component scale regression:
#' For root \eqn{r}, let \eqn{t_r\ge0} have its SD intercept law, \eqn{\gamma_r}
#' the log-SD slopes and \eqn{x_{ir}} the nonintercept design for row \eqn{i}.
#' The root SD is \eqn{d_{ir}=t_r\exp(x_{ir}^\top\gamma_r)}.
#' For block \eqn{b} with root \eqn{r(b)} and realized variance share \eqn{q_b},
#' the multiplier is \eqn{s_{ib}=\sqrt{q_b}d_{i,r(b)}}. The row variance
#' from this block is \eqn{s_{ib}^2\sum_{h:\,\mathrm{owner}(h)=b}a_h K_{h,ii}},
#' using the weights and kernel diagonals in `.prediction_variances()`.
#'
#' @section Derivation:
#' 1. `.component_scale_plan()` assigns named components or individual
#'    blocks. Untouched nested groups retain a split. Unassigned blocks
#'    in a partially targeted group receive separate intercepts.
#'    Null SDs are zero. A closed gate removes that variance.
#' 2. Pass the model, draws and optional prediction frame to
#'    `BayesTools::bt_component_scales()` for `roots`. Independent axes
#'    use the RMS base of `.explicit_scale_plan()`.
#' 3. Select by `block_root` and multiply by the square root of `shares`.
#'    With `newdata = TRUE` average the fitted multipliers within draw
#'    and block before evaluating the pooled design.
#' 4. Conditional Gaussian deviations with base kernel \eqn{K_h} and
#'    coefficient \eqn{a_h} contribute
#'    \deqn{a_h s_{ib}s_{jb}K_{h,ij}=a_h q_b d_{i,r(b)}d_{j,r(b)}K_{h,ij}.}
#'    `.component_scale_kernels()` puts the share in the graph coefficient
#'    on the right. R uses the unshared weight with the multipliers on the left.
#'
#' @section What must not change:
#' Apply each variance share once. The SD intercept is on the natural
#' scale, so zero stays zero. Independent blocks add covariances.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-component-scale.R`
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param a Prepared analysis.
#' @param draws Posterior or evaluation rows.
#' @param newdata Optional predictors or TRUE to average over fitted rows.
#' @return Named list of draw by row multiplier matrices.
#' @noRd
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
  # study:x is the interaction if the moderators have one, and tau(x) the SD
  # of the slope of x if there is one
  if (label %in% .term_names(a) || .names_coefficient(a, label)) return(NULL)
  for (root in a$component_scale$roots) {
    if (length(root$axis_ids)) next
    # '<block>: tau' is the SD of the block: with predictors, at the intercept.
    owner <- !root$label %in% c(names(a$mv$blocks), a$mv$component_map$id, a$mv$component_map$label) ||
      (length(root$ids) > 0L && length(root$blocks) == 1L)
    suffix <- sub("^tau_", "", root$id)
    pub_lbl <- .scale_root_label(a, root)
    # tau(block) is the realized SD of a block of an allocation, not its total.
    lbl_variants <- if (isTRUE(root$allocated)) root$label else
      unique(c(root$label, pub_lbl, if (length(root$blocks) == 1L) root$blocks[1L]))
    for (term in .term_names(a, root$design)) {
      intercept <- term == "intercept"
      key <- if (intercept) root$id else paste0(root$prefix, term)
      display <- if (intercept) "exp(intercept)" else term
      id <- paste0("log_", root$id, "_", term)
      # the SD itself, and not the intercept of its formula
      sd <- if (intercept) c(key, if (owner) c(paste0(lbl_variants, ": tau"), paste0("tau(", lbl_variants, ")")))
      aliases <- c(id, key, paste0(lbl_variants, ": ", display), paste0(suffix, ":", term),
                   paste0("(log_", root$id, ") ", term), sd)
      if (label %in% aliases) {
        logged <- intercept && label %in% c(id, paste0("(log_", root$id, ") intercept"))
        return(list(root = root, key = if (logged) id else key, term = term, logged = logged, intercept = intercept && !label %in% sd))
      }
    }
  }
  NULL
}

# tau(study) for the id tau_study of a random effect with a scale formula
.scale_sd_label <- function(a, id) {
  for (root in a$component_scale$roots) {
    if (root$id == id) {
      label <- paste0("tau(", .scale_root_label(a, root), ")")
      return(if (.names_coefficient(a, label)) .common_sd(a) else label)
    }
  }
  id
}

# The tables name the SD of a single random effect with one SD tau, also when
# the scale formula belongs to the random effect.
.sole_scale <- function(a) {
  roots <- a$component_scale$roots
  length(roots) == 1L && !length(roots[[1L]]$axis_ids) && length(a$mv$blocks) == 1L && !.mean_variance_anchor(a)
}

# The only random effect has one SD for its random slopes. tau and tau2 select it
# by the name of the tables.
.sole_common <- function(a, label) {
  roots <- a$component_scale$roots
  if (length(roots) != 1L || length(a$mv$blocks) != 1L || !.mean_variance_anchor(a) ||
      label %in% a$design$terms || !label %in% c("tau", "tau2", "tau_total", "tau2_total")) return(label)
  paste0(sub("_total$", "", label), "_common")
}

# 'study: x' for the key scale:study:x, x for the key scale:x
.scale_key_label <- function(a, key) {
  for (root in a$component_scale$roots) {
    if (startsWith(key, root$prefix)) return(paste0(.scale_root_label(a, root), ": ", substring(key, nchar(root$prefix) + 1L)))
  }
  sub("^scale:", "", key)
}

# The printed name f[dif: b] of the cell f[b] of a scale formula
.scale_cell <- function(a, d, label) {
  term <- gsub("\\[[^]]*\\]", "", label)
  if (term == label || !term %in% setdiff(.term_names(a, d), "intercept")) return(label)
  cells <- .term_cells(a$original[[d$prefix]]$design, term)
  index <- if (!is.null(cells)) tryCatch(BayesTools::bt_resolve_cell(label, cells$cells), BayesTools_cell_error = function(e) NULL)
  if (length(index) == 1L) cells$labels[index] else label
}

# The rows below 'Scale tau(study)' are x and exp(intercept). Without another
# parameter of that name they are those of 'study: x'. summary_heterogeneity()
# names the SDs of a clustered model tau [within] and tau [between].
.scale_name <- function(a, label, component = "auto") {
  if (component == "scale" && label == "intercept" && (!is.null(a$scale) || !is.null(a$component_scale))) label <- "exp(intercept)"
  if (label == "heterogeneity" && !component %in% c("mods", "location")) label <- "tau"
  if (!component %in% c("mods", "location") && label != .sole_common(a, label)) return(.sole_common(a, label))
  if (is.null(a$mv) && label %in% .cluster_names) return(sub(" \\[(.*)\\]$", "(\\1)", label))
  if (.sole_scale(a) && !component %in% c("mods", "location") && !label %in% a$design$terms &&
      label %in% c("tau", "tau2", "tau_total", "tau2_total")) {
    return(paste0(names(a$mv$blocks), ": ", sub("_total$", "", label)))
  }
  # One scale formula for several random effects gives the SD of their total
  if (length(a$component_scale$roots) == 1L && !length(a$component_scale$roots[[1L]]$axis_ids) && length(a$mv$blocks) > 1L &&
      !component %in% c("mods", "location") && label %in% c("tau", "tau2") &&
      !label %in% a$design$terms) {
    return(paste0(label, "_total"))
  }
  roots <- Filter(function(root) !length(root$axis_ids) && length(root$ids) > 0L, a$component_scale$roots)
  if (!length(roots) || component != "scale" && (component != "auto" || label %in% names(.printed_coefficients(a, scales = FALSE)))) return(label)
  if (component == "auto" && gsub("\\[[^]]*\\]", "", label) %in% .term_names(a)) return(label)
  cell <- .split_component_scale_prefix(a, label)
  if (!is.null(cell) && (named <- .scale_cell(a, cell$root$design, cell$rest)) != cell$rest) {
    return(paste0(.scale_root_label(a, cell$root), ": ", named))
  }
  cells <- vapply(roots, function(root) .scale_cell(a, root$design, label), "")
  own <- mapply(function(root, label) {
    label == "exp(intercept)" || label %in% c(names(.printed_terms(a, root$design)), setdiff(.term_names(a, root$design), "intercept"))
  }, roots, cells)
  if (!any(own)) {
    # year:x is the scale coefficient x of year, also next to that interaction
    # of the moderators, but not if a scale formula has the interaction
    term <- gsub("\\[[^]]*\\]", "", label)
    if (component == "scale" && !any(vapply(roots, function(root) term %in% .term_names(a, root$design), NA))) {
      for (root in roots) {
        owner <- paste0(sub("^tau_", "", root$id), ":")
        rest <- trimws(substring(label, nchar(owner) + 1L))
        known <- c(names(.printed_terms(a, root$design)), setdiff(.term_names(a, root$design), "intercept"))
        if (startsWith(label, owner) && (rest %in% known || gsub("\\[[^]]*\\]", "", rest) %in% known)) {
          return(paste0(.scale_root_label(a, root), ": ", rest))
        }
      }
    }
    return(label)
  }
  names <- paste0(vapply(roots[own], function(root) .scale_root_label(a, root), ""), ": ", cells[own])
  if (length(names) > 1L) .invalid(paste0("Several random effects have this scale coefficient. Use ", paste0("'", names, "'", collapse = " or "), "."))
  names
}

# The total of random effects with separate scales has no prior of its own.
# With one scale for all of them it is the SD of that scale.
.component_total <- function(a, label) {
  if (is.null(a$component_scale)) return(NULL)
  roots <- a$component_scale$roots
  ref <- .parse_parameter_ref(.label_strip_mu(label), blocks = names(a$mv$blocks))
  if (ref$key %in% c("tau", "tau2", "tau2_prop") && !is.null(ref$arg) && ref$arg %in% .sd_labels(a$mv$structure)) {
    .density_stop(paste("The SDs and variance shares of the coefficients of a random effect with a scale formula of its own are available",
                        "in summaries, draws and posterior plots, but not in tests and prior plots."), kind = "method")
  }
  total <- ref$key %in% c("tau_total", "tau2_total") && is.null(ref$arg)
  if (!is.null(ref$owner) || !total && !(ref$key == "tau2_prop" && !is.null(ref$arg))) return(NULL)
  if (total && length(roots) == 1L && !length(roots[[1L]]$axis_ids)) return(roots[[1L]])
  .density_stop(paste("The random effects have separate scales. Their total SD and its variance shares are available",
                      "in summaries, draws and posterior plots, but not in tests and prior plots. Choose a single random effect."),
                kind = "method")
}

# The SD of a random effect with predictors of its own is the one at the
# fitted origin, as in summary_heterogeneity(). pooled_heterogeneity() averages it.
# A scale formula without predictors has one only for component = "scale".
.intercept_sd <- function(a, label, component = "auto") {
  if (label %in% c("tau_total", "tau2_total") && length(a$mv$blocks) > 1L && !length(a$mv$switches) &&
      is.null(a$component_scale) && length(setdiff(a$scale$terms, "intercept")) && .total_is_root(a)) {
    return(list(id = "tau", variance = label == "tau2_total", label = label))
  }
  block <- .block_label(a, .block_sd_label(a, .component_coordinate(a$mv, label)))
  if (is.null(block) || !block$field %in% c("tau", "tau2", "tau_common", "tau2_common")) return(NULL)
  id <- if (!is.null(a$component_scale)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[block$index]]]
    if ((length(root$ids) || component == "scale" && !isTRUE(root$allocated)) && length(root$blocks) == 1L && !length(root$axis_ids)) root$id
  } else if (length(a$mv$blocks) == 1L && length(setdiff(a$scale$terms, "intercept"))) "tau"
  if (!is.null(id)) list(id = id, variance = startsWith(block$field, "tau2"), label = label)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reporting the component scale intercept
#'
#' Prepares the scale columns for summaries and influence diagnostics.
#'
#' @section Model and estimand of the SD at the reference design:
#' The intercept is the root SD before allocation at zero nonintercept
#' predictors in the reporting basis. Slopes describe changes in log SD.
#' Explicit plans return no display blocks.
#'
#' @section Derivation:
#' 1. Retain the SD `sd` separately. Transform \eqn{(0,\gamma^\top)^\top}
#'    by the coefficient map of `.reporting()` for the requested units.
#' 2. If the transformed vector is \eqn{a}, the transformed linear predictor
#'    has constant \eqn{a_1}. Thus `Z` has first entry \eqn{t\exp(a_1)}
#'    and remaining entries \eqn{a_{-1}}. Map each term to its displayed
#'    coordinates by `W` and preserve its event.
#'
#' @section What must not change:
#' An exact zero intercept stays zero. This parameter is distinct from
#' an average of row SDs.
#'
#' @section Decisions:
#' `2026-12-29-heterogeneity-at-the-scale-intercept`
#'
#' @section Checks:
#' * `tests/testthat/test-component-scale.R`
#' * `tests/testthat/test-influence.R`
#'
#' @param a Analysis with named scale roots.
#' @param standardized Requested design basis.
#' @return Display blocks with draw columns, term labels and inclusion events.
#' @noRd
.component_scale_display <- function(a, standardized, coding = "effects") {
  if (isTRUE(a$component_scale$explicit)) return(list())
  result <- list()
  for (root in a$component_scale$roots) {
    pub_lbl <- .scale_root_label(a, root)
    d <- root$design
    Z <- a$draws[, c(root$id, root$ids), drop = FALSE]
    sd <- Z[, 1L]
    Z[, 1L] <- 0
    Z <- Z %*% t(.reporting(a, d, standardized)$basis[1L, , drop = FALSE])
    Z[, 1L] <- ifelse(sd == 0, 0, sd * exp(Z[, 1L]))
    if (any(!is.finite(Z))) .intercept_sd_range()
    terms <- c(list(intercept = list(values = Z, labels = "exp(intercept)", role = "sd")),
               .reported_terms(a, d, standardized, coding))
    for (term in names(terms)) {
      key <- if (term == "intercept") root$id else paste0(root$prefix, term)
      own <- terms[[term]]
      result[[key]] <- list(values = own$values, labels = paste0(pub_lbl, ": ", own$labels), clean_labels = own$labels,
                            role = own$role, axes = own$axes,
                            event = if (term == "intercept") a$events[, key] else own$event, defined = own$defined, section = "scale",
                            root_id = root$id, root_label = pub_lbl,
                            root_targeted = isTRUE(root$targeted) && length(root$ids) > 0L,
                            root_blocks = root$blocks, term = term)
    }
  }
  result
}


.heterogeneous_axes <- function(shape) {
  !is.null(shape) && length(.sd_labels(shape)) > 1L && shape$type %in% c("us", "diag", "hcs", "har")
}

# Every axis has an independent SD with its own law. Use the
# RMS only as a derived unit for presenting the coefficient covariance.
# The zero vector has zero covariance and no defined variance proportions.
# See `.explicit_scale_plan()` for RMS normalization of independent SD units.
.independent_axis_plan <- function(shape, laws, owner) {
  p <- length(.sd_labels(shape))
  ids <- paste0("axisSD",owner,"x",seq_len(p))
  square <- lapply(ids,function(id) substitute(x^2,list(x=as.name(id))))
  total <- Reduce(function(x,y) substitute(a+b,list(a=x,b=y)),square)
  rms <- substitute(sqrt(s/n+(s==0)), list(s=total,n=p))
  axis <- lapply(ids,function(id) substitute(a/b,list(a=as.name(id),b=rms)))
  if (length(shape$units)) axis <- axis[shape$sd_index]
  weights <- lapply(seq_len(nrow(shape$pairs)), function(k) {
    i <- shape$pairs[k,1L]
    j <- shape$pairs[k,2L]
    substitute(a*b*r,list(a=axis[[i]],b=axis[[j]],r=shape$correlation[[i,j]]))
  })
  fields <- as.list.environment(shape, all.names=TRUE)
  fields$axis_ids <- ids
  fields$multipliers <- axis
  fields$expressions <- weights
  fields$laws <- c(setNames(laws, ids), shape$laws[!startsWith(names(shape$laws),"share")])
  bt_record("bt_covariance", fields)
}

.validate_scale_sources <- function(mv, scale, components) {
  for (key in names(mv$sources)) {
    source <- mv$sources[[key]]
    if (isTRUE(mv$complete) || length(mv$settings$allocation)) {
      .invalid("A block with a scale binding cannot also inherit a separate SD or allocation.")
    }
    if (is.null(components)) {
      expected <- "tau"
      active <- !is.null(scale)
      if (length(mv$blocks) != 1L) {
        .invalid("Bind a common scale to the allocation root or specify a named component scale.")
      }
    } else {
      j <- match(key, names(mv$blocks))
      root <- components$roots[[components$block_root[j]]]
      if (length(root$blocks) != 1L) .invalid("A shared scale belongs to the allocation root.")
      expected <- root$id
      active <- root$targeted
    }
    if (!active || source$shape != "row" || !identical(source$source, expected)) {
      stop(errorCondition(paste("The scale binding for",key,"requires a scale predictor with row source",expected),
                          class=c("RoBMA_prior_scale_source_target","RoBMA_prior_error","RoBMA_input_error")))
    }
  }
}
