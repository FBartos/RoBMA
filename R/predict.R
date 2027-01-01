# Grouping variables and covariance axes are needed for marginal predictions
# at a new design. Keep identifiers, never the formula evaluation environment.
.mv_metadata <- function(forms, terms, data, R, Rscale, structure) {
  groups <- list()
  for (form in forms) {
    variables <- all.vars(form$grouping)
    for (j in seq_along(form$groups)) {
      key <- names(form$groups)[j]
      if (!length(variables)) .invalid("A random formula needs explicit grouping identifiers.")
      scale <- if (is.null(R[[key]])) FALSE else if (is.null(names(Rscale))) Rscale[[1L]] else Rscale[[key]]
      indexed <- form$kind %in% c("cs", "hcs", "ar", "har", "car")
      axis <- if (indexed) all.vars(form$expr)
      levels <- if (indexed) {
        values <- .index_values(data, axis)
        if (is.factor(values)) levels(values) else sort(unique(values))
      }
      # A combined label is for display only. Preserve the observed
      # tuples so that a new combination such as ("a", "b.c") cannot
      # impersonate a fitted ("a.b", "c") cell.
      cells <- if (length(axis) > 1L) {
        rows <- match(levels, as.character(values))
        lapply(data[axis], function(x) if (is.factor(x)) as.character(x[rows]) else x[rows])
      }
      cols <- attr(form$groups[[j]], "group_columns", exact = TRUE)
      if (is.null(cols)) cols <- variables[seq_len(length(variables) - j + 1L)]
      fitted_tuples <- NULL
      if (!is.null(R[[key]]) && length(cols) > 1L) {
        g <- form$groups[[j]]
        lvls <- levels(g)
        rows_lvl <- match(lvls, as.character(g))
        g_facs <- attr(g, "group_factors", exact = TRUE)
        raw_cols <- if (!is.null(g_facs) && length(g_facs) == length(cols)) {
          lapply(g_facs, function(f) as.character(f)[rows_lvl])
        } else {
          lapply(cols, function(nm) as.character(.group_factor(data[[nm]], nm))[rows_lvl])
        }
        # named by the row of the group in R
        fitted_tuples <- setNames(do.call(paste, c(raw_cols, list(sep = "\x1f"))), .covariance_rows(g, rownames(R[[key]])))
      }
      groups[[key]] <- list(columns = cols,
                            R = R[[key]], scaling = scale, axis = axis, levels = levels, cells = cells,
                            fitted_tuples = fitted_tuples)
    }
  }
  list(prediction_groups = groups)
}

.effect_plan <- function(a, j) {
  if (!is.null(a$mv$components)) return(a$mv$components[[j]])
  a$mv$structure
}

# A block whose SD is a share of that of a separate allocation.
.is_allocated <- function(a, j) {
  !is.null(a$component_scale) && isTRUE(a$component_scale$roots[[a$component_scale$block_root[j]]]$allocated)
}

.block_owner <- function(a) {
  if (!is.null(a$mv$owner)) return(a$mv$owner)
  if (length(a$mv$blocks) == 1L) return(rep(1L, length(a$mv$kernel)))
  seq_along(a$mv$blocks)
}

# Model and estimand in `.prediction_geometry()`.
.prediction_group <- function(spec, newdata) {
  missing <- setdiff(spec$columns, names(newdata))
  if (length(missing)) {
    if (!is.null(spec$R)) .invalid(paste("Known R requires grouping identifiers", paste(missing, collapse = ", ")))
    return(factor(seq_len(nrow(newdata))))
  }
  values <- lapply(spec$columns, function(name) .check_identifiers(newdata[[name]]))
  absent <- Reduce(`|`, lapply(values, is.na))
  if (any(absent)) {
    if (!is.null(spec$R)) .invalid("Known R requires complete grouping identifiers.")
    group <- integer(nrow(newdata))
    group[absent] <- -seq_len(sum(absent))
    group[!absent] <- as.integer(.nested_group_factor(Map(function(value, name) .group_factor(value[!absent], name), values, spec$columns)))
    return(factor(group))
  }
  factors <- Map(.group_factor, values, spec$columns)
  group <- .nested_group_factor(factors)
  if (!is.null(spec$R) && !is.null(spec$fitted_tuples) && length(spec$columns) > 1L) {
    if (isTRUE(attr(group, "ambiguous_dot_labels", exact = TRUE))) {
      .invalid("Distinct nested grouping combinations collide under '.' labels for the group covariance.")
    }
    raw_tuples <- do.call(paste, c(lapply(factors, as.character), list(sep = "\x1f")))
    rows <- .covariance_rows(group, rownames(spec$R))[as.integer(group)]
    if (any(raw_tuples != spec$fitted_tuples[match(rows, names(spec$fitted_tuples))], na.rm = TRUE)) {
      .invalid("New nested grouping tuple collides with a fitted '.' label for the group covariance.")
    }
  }
  group
}

# Model and estimand in `.prediction_geometry()`.
.prediction_design <- function(plan, spec, newdata) {
  if (!is.null(plan$design)) return(bt_design_at(plan$design, newdata))
  if (length(spec$axis) > 1L) {
    if (!all(spec$axis %in% names(newdata))) .invalid("Supply every predictor of the random index.")
    cell_key <- function(cols) do.call(paste, c(unname(cols), sep = ":"))
    encode <- function(data) lapply(spec$axis, function(id) match(data[[id]], spec$cells[[id]]))
    index <- match(cell_key(encode(newdata)), cell_key(encode(spec$cells)))
  } else {
    index <- match(.index_values(newdata, spec$axis), spec$levels)
  }
  if (length(index) != nrow(newdata) || anyNA(index)) {
    .invalid(paste("Supply fitted levels of", paste(spec$axis, collapse = ", "), "for the indexed covariance."))
  }
  diag(length(spec$levels))[index, , drop = FALSE]
}

# The kernel order and the (i,j) coefficient pairs are declared at fit
# time. Preserve that order when evaluating a new design.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random design and marginal SDs
#'
#' Builds covariance terms for scale prediction and `.prediction_random()`.
#'
#' @section Model and estimand of predictive random covariance:
#' For a block, coefficients in groups \eqn{g,h} are jointly Gaussian with
#' cross covariance \eqn{R_{gh}G}. Their row contributions are \eqn{u_i=t_i z_i^Tb_{g_i}}.
#' Scale prediction returns the square root of the diagonal of the sum
#' of the requested independent block covariances.
#'
#' @section Derivation:
#' 1. Map grouping tuples to `group`. Form `R` from group identity or the
#'    declared covariance. Obtain `Z` from `BayesTools::bt_design_at()`
#'    on the fitted design and new rows, or select fitted indicator columns.
#' 2. Expand \eqn{C_{ik}=t_i t_k R_{g_i g_k}z_i^TGz_k}. Each unique pair
#'    \eqn{l\le r} contributes a `kernel`
#'    \deqn{K_{lr,ik}=R_{g_i g_k}(z_{il}z_{kr}+1\{l\ne r\}z_{ir}z_{kl}).}
#' 3. Multiply the kernel diagonals by their `weights`, then by `sd`
#'    squared. Sum over group members before taking roots. Component
#'    outputs condition on their own active block union.
#'
#' @section What must not change:
#' Keep both cross terms and the fitted pair order. Allocation enters
#' once, via weights or the component scales. Keep known group diagonals.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param newdata Prediction rows or NULL for fitted design.
#' @return Grouping indices, kernels and block owners.
#' @noRd
.prediction_geometry <- function(a, newdata) {
  mv <- a$mv
  if (is.null(newdata)) return(list(groups = mv$terms, kernel = mv$kernel, owner = .block_owner(a)))
  groups <- kernels <- list()
  for (j in seq_along(mv$blocks)) {
    key <- names(mv$blocks)[j]
    spec <- mv$prediction_groups[[key]]
    if (is.null(spec)) .invalid("A fitted grouping declaration is unavailable.")
    rows <- newdata
    if (!is.null(spec$R)) for (name in Reduce(intersect, list(spec$columns, names(rows), names(a$raw_data)))) {
      rows[[name]] <- .fitted_labels(rows[[name]], a$raw_data[[name]], name)
    }
    group <- .prediction_group(spec, rows)
    groups[[key]] <- group
    if (!is.null(spec$R)) .check_group_rows(group, spec$R)
    R <- .group_kernel(group, spec$R, spec$scaling)
    plan <- .effect_plan(a, j)
    kernels <- c(kernels, .design_kernels(R, plan, if (!is.null(plan)) .prediction_design(plan, spec, newdata)))
  }
  owner <- .block_owner(a)
  if (length(kernels) != length(owner)) .invalid("The fitted covariance basis is incomplete.")
  list(groups = groups, kernel = kernels, owner = owner)
}

# A common SD uses the fitted kernel weights, including their variance
# allocations. Separate SD sources already include their allocations.
# Never multiply an allocation twice.
# Model and estimand in `.prediction_geometry()`.
.prediction_scales <- function(a, newdata = NULL) {
  if (is.null(a$component_scale)) return(.tau_draws(a, newdata))
  .component_scales(a, a$draws, newdata)
}

.mv_row_scales <- function(tau, i) {
  if (is.list(tau)) lapply(tau, function(x) x[i, ]) else tau[i, ]
}

.block_sd <- function(tau, j) if (is.list(tau)) tau[[j]] else tau

# Canonical D6b parent formula labels (e.g. "study/obs", "nested", "site")
# derived from formula-order grouping columns or explicit user names.
.canonical_parent_names <- function(mv) {
  if (is.null(mv) || !length(mv$component_names)) return(character(0))
  keys <- names(mv$blocks)
  owners <- if (!is.null(mv$component_plan$owners)) mv$component_plan$owners else NULL
  raw_names <- as.character(mv$component_names)
  out <- character(length(raw_names))
  for (f in seq_along(raw_names)) {
    raw <- raw_names[f]
    if (!grepl("^component [0-9]+$", raw)) {
      out[f] <- raw
      next
    }
    sub_idx <- if (!is.null(owners)) which(owners == f) else if (length(raw_names) == length(keys)) f else integer(0)
    if (length(sub_idx) == 1L) {
      k <- keys[sub_idx]
      cols <- if (!is.null(mv$prediction_groups[[k]])) mv$prediction_groups[[k]]$columns else NULL
      out[f] <- if (length(cols)) paste(cols, collapse = ":") else k
    } else if (length(sub_idx) > 1L) {
      col_sets <- lapply(keys[sub_idx], function(k) {
        if (!is.null(mv$prediction_groups[[k]])) mv$prediction_groups[[k]]$columns else NULL
      })
      lens <- lengths(col_sets)
      best <- if (any(lens > 0L)) col_sets[[which.max(lens)]] else NULL
      out[f] <- if (length(best) > 1L) paste(best, collapse = "/") else raw
    } else {
      out[f] <- raw
    }
  }
  out
}

# Canonical D6b public component vocabulary derived from formula-order grouping
# columns or explicit user names, working seamlessly on both new and cached fits.
.canonical_component_map <- function(mv) {
  map <- mv$component_map
  if (is.null(map) || !nrow(map)) return(map)
  if ("d6b" %in% names(map) && isTRUE(all(map$d6b))) return(map)
  out <- map
  out$legacy_id <- as.character(map$id)
  out$legacy_label <- as.character(map$label)
  raw_parents <- if (length(mv$component_names)) as.character(mv$component_names) else character(0)
  canon_parents <- .canonical_parent_names(mv)
  has_owner <- "owner" %in% names(out)
  for (i in seq_len(nrow(out))) {
    k <- as.character(out$key[i])
    cur <- as.character(out$label[i])
    cols <- if (!is.null(mv$prediction_groups[[k]])) mv$prediction_groups[[k]]$columns else NULL
    col_lbl <- if (length(cols)) paste(cols, collapse = ":") else k
    own <- if (has_owner) as.integer(out$owner[i]) else NA_integer_
    n_sib <- if (has_owner && !is.na(own)) sum(out$owner == own) else 1L
    raw_p <- if (!is.na(own) && length(raw_parents) >= own) raw_parents[own] else NA_character_
    canon_p <- if (!is.na(own) && length(canon_parents) >= own) canon_parents[own] else NA_character_
    is_named_parent <- !is.na(raw_p) && !grepl("^component [0-9]+$", raw_p)
    rev_str <- if (length(cols) > 1L) paste(rev(cols), collapse = "_") else ""
    is_gen <- grepl("^component [0-9]+($|: )", cur)
    is_rev_nested <- (nzchar(rev_str) && (
      identical(k, rev_str) ||
      (is_named_parent && identical(k, paste0(raw_p, "_", rev_str))) ||
      identical(cur, rev_str) ||
      (is_named_parent && identical(cur, paste0(raw_p, ": ", rev_str)))
    )) || (is_named_parent && n_sib > 1L && length(cols) >= 1L &&
           identical(k, paste0(raw_p, "_", paste(rev(cols), collapse = "_"))))
    if (is_gen || is_rev_nested) {
      if (is_named_parent && n_sib > 1L) {
        new_lbl <- paste0(raw_p, ": ", col_lbl)
        out$id[i] <- new_lbl
        out$label[i] <- new_lbl
      } else {
        out$id[i] <- col_lbl
        out$label[i] <- col_lbl
      }
    }
  }
  out$d6b <- TRUE
  out
}

# Resolve a parent formula selector (canonical name, parenthesized name, or
# legacy "component 1" / "component_1") to its canonical parent name.
.parent_component_name <- function(mv, selector) {
  if (is.null(mv) || !length(mv$component_names)) return(NULL)
  canon <- .canonical_parent_names(mv)
  raw <- as.character(mv$component_names)
  hits <- integer(0)
  for (f in seq_along(canon)) {
    aliases <- unique(c(
      canon[f],
      paste0("(", canon[f], ")"),
      raw[f],
      paste("component", f),
      paste0("component_", f)
    ))
    if (selector %in% aliases) hits <- c(hits, f)
  }
  if (length(hits) == 1L) return(canon[hits])
  NULL
}

# Match a public selector to the stored owner before evaluating its
# variance. Retain internal keys and legacy generated labels as aliases.
.component_key <- function(mv, selector) {
  if (selector %in% c("all", "total")) return(selector)
  map <- .canonical_component_map(mv)
  if (is.null(map)) return(selector)
  match_cols <- intersect(c("id", "label", "key", "legacy_id", "legacy_label"), names(map))
  hit_mat <- matrix(
    vapply(match_cols, function(col) as.character(map[[col]]) == selector, logical(nrow(map))),
    nrow = nrow(map)
  )
  hits <- which(rowSums(hit_mat) > 0L)
  if (length(hits) > 1L) .invalid("Ambiguous random component. Name the formulas explicitly.")
  if (length(hits)) return(as.character(map$key[hits]))
  parent <- .parent_component_name(mv, selector)
  if (!is.null(parent)) return(parent)
  selector
}

.component_labels <- function(mv, keys, field = "label") {
  map <- .canonical_component_map(mv)
  if (is.null(map)) return(keys)
  index <- match(keys, map$key)
  present <- !is.na(index)
  keys[present] <- as.character(map[[field]][index[present]])
  if (any(!present) && length(mv$component_names)) {
    raw_p <- as.character(mv$component_names)
    canon_p <- .canonical_parent_names(mv)
    for (idx in which(!present)) {
      p_hit <- match(keys[idx], raw_p)
      if (!is.na(p_hit)) keys[idx] <- canon_p[p_hit]
    }
  }
  keys
}

.scale_root_label <- function(a, root) {
  lbl <- as.character(root$label)[1L]
  blks <- root$blocks
  if (!length(blks) || is.null(a$mv)) return(lbl)
  if (length(blks) == 1L) {
    canon <- .component_labels(a$mv, blks[1L])
    cols <- a$mv$prediction_groups[[blks[1L]]]$columns
    if (identical(lbl, blks[1L]) || grepl("^component [0-9]+$", lbl) ||
        (length(cols) > 1L && identical(lbl, paste(rev(cols), collapse = "_")))) {
      return(canon)
    }
    return(lbl)
  }
  if (grepl("^component [0-9]+$", lbl)) {
    col_sets <- lapply(blks, function(k) {
      if (!is.null(a$mv$prediction_groups[[k]])) a$mv$prediction_groups[[k]]$columns else NULL
    })
    lens <- lengths(col_sets)
    best <- if (any(lens > 0L)) col_sets[[which.max(lens)]] else NULL
    if (length(best) > 1L) return(paste(best, collapse = "/"))
  }
  lbl
}

# Model and estimand in `pooled_heterogeneity.brma()`.
.scale_groups <- function(a) {
  keys <- names(a$mv$blocks)
  if (is.null(a$component_scale)) {
    cnames <- .canonical_parent_names(a$mv)
    if (length(cnames) > 1L && length(cnames) < length(keys)) {
      owners <- a$mv$component_plan$owners
      return(setNames(lapply(seq_along(cnames), function(j) keys[owners == j]), cnames))
    }
    return(setNames(as.list(keys), keys))
  }
  roots <- a$component_scale$roots
  labels <- vapply(roots, function(root) {
    if (length(root$blocks) == 1L) root$blocks[1L] else .scale_root_label(a, root)
  }, "")
  setNames(lapply(roots, function(root) root$blocks), labels)
}

# Inclusion of a block requires every switch between that block and its
# root. A collection contributes if at least one of its blocks is active.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inclusion and positive variance
#'
#' Defines populations for conditional scales, allocations, plots and posterior draws.
#'
#' @section Model and estimand of active random sources:
#' Let \eqn{A_j} denote inclusion of block \eqn{j} and
#' \eqn{A(B)=\bigcup_{j\in B}A_j}. For a gated share of \eqn{B} in split
#' \eqn{S}, require \eqn{A(B)\cap A(S\setminus B)} and any applicable
#' positive-root condition. One active competitor suffices. Use the
#' enclosing split for a nested share and omit undefined ratios.
#'
#' @section Derivation:
#' 1. Use the intersection of gates along each `path`, or the event
#'    for the owning SD or switch. Form the union into `active`.
#' 2. Distinguish inclusion from positive support. A mixture assigns mass
#'    \eqn{\sum_k p_k 1\{U_k>0\}} to positive scales for its nonnegative
#'    components with upper bounds \eqn{U_k}. Read the selected prior or null
#'    branch and its component choices for the realized positive-root mask.
#' 3. Cluster allocation combines its inclusion with positive common SD.
#'    `.share_active()` checks positive common SD where applicable and
#'    intersects the two unions for gated or component scales.
#'
#' @section What must not change:
#' An included point zero and an excluded nonzero null are different events.
#' Never classify inclusion by thresholding a posterior coefficient.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-draws.R`
#' * `tests/testthat/test-component-scale.R`
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param keys Requested block keys.
#' @return Logical mask over posterior draws.
#' @noRd
.block_active <- function(a, keys) {
  n <- nrow(a$events)
  if (!length(keys)) return(.heterogeneity_event(a))
  if (!all(keys %in% names(a$mv$blocks))) .invalid("Unknown random block in conditional inference.")
  active <- rep(FALSE, n)
  if (.heterogeneity_absent(a)) return(active)
  for (key in keys) {
    if (length(a$mv$gate_paths)) {
      path <- a$mv$gate_paths[[key]]
      if (!length(path)) return(rep(TRUE, n))
      active <- active | (rowSums(a$events[, path, drop = FALSE]) == length(path))
    } else {
      id <- .scale_event(a, key)
      if (!is.null(a$component_scale) && .law_positive_prob(a$priors[[id]]) == 0) next
      active <- active | a$events[, id]
    }
  }
  active
}

# Declared positive-SD probability of a scalar or bt_mixture prior/null law.
# Model and estimand in `.block_active()`.
.law_positive_prob <- function(law) {
  if (is.null(law)) return(0)
  if (inherits(law, "bt_mixture")) {
    sum(law$probability[vapply(law$laws, function(l) l$upper > 0, logical(1L))])
  } else if (law$upper > 0) 1 else 0
}

# Declared positive-SD indicator for a root SD parameter (e.g., "tau" or a
# component-scale root id), without reconstructing semantics from draws.
# Model and estimand in `.block_active()`.
.root_positive_event <- function(a, id) {
  if (is.null(a$events)) return(logical())
  n <- nrow(a$events)
  ev <- if (id %in% colnames(a$events)) a$events[, id] else rep(TRUE, n)
  out <- rep(TRUE, n)
  check_law <- function(law, mask, branch) {
    if (is.null(law)) return(invisible(NULL))
    if (inherits(law, "bt_mixture")) {
      z_idx <- which(vapply(law$laws, function(l) l$upper == 0, logical(1L)))
      ch <- a$fit$choices[[id]][[branch]]
      if (length(z_idx) && !is.null(ch)) out[mask & ch %in% z_idx] <<- FALSE
    } else if (law$upper == 0) {
      out[mask] <<- FALSE
    }
  }
  check_law(a$priors[[id]], ev, "on")
  check_law(a$nulls[[id]], !ev, "off")
  out
}

# Model and estimand in `.block_active()`.
.tau_positive_event <- function(a) {
  if (is.null(a$events)) return(logical())
  if (!is.null(a$component_scale)) return(rep(TRUE, nrow(a$events)))
  .root_positive_event(a, "tau")
}

# How the draws with positive heterogeneity are described. NULL if every
# model has it.
# Model and estimand in `.block_active()`.
.tau_positive_text <- function(a) {
  mass <- if ("tau" %in% names(a$model$inclusion)) a$model$inclusion[["tau"]] else 1
  p_on <- .law_positive_prob(a$priors$tau)
  p_off <- .law_positive_prob(a$nulls$tau)
  on_zero <- mass > 0 && p_on < 1
  off_zero <- (1 - mass) > 0 && p_off < 1
  if (!on_zero && !off_zero) return(NULL)
  if (!on_zero && p_off == 0) "inclusion of tau" else if (p_on == 0 && !off_zero) "exclusion of tau" else "positive tau"
}

# The allocation between and within clusters has no effect on the
# observations without heterogeneity, as the variance shares of BMA.mv().
# Model and estimand in `.block_active()`.
.cluster_allocation_event <- function(a) a$events[, "rho"] & .tau_positive_event(a)

# A variance proportion V(target_keys) / V(denom_keys) is non-degenerate in
# (0, 1) iff the root SD is positive, target_keys has active variance, and at
# least one competing block in denom_keys \ target_keys also has active variance.
# Ungated shared-root splits depend only on positive root variance (not on
# whether a nonzero heterogeneity null was selected).
# Model and estimand in `.block_active()`.
.share_active <- function(a, target_keys, denom_keys = names(a$mv$blocks)) {
  n <- nrow(a$events)
  other_keys <- setdiff(denom_keys, target_keys)
  if (!length(target_keys) || !length(other_keys)) return(rep(FALSE, n))
  ev <- .tau_positive_event(a)
  if (length(a$mv$gate_paths) || length(a$mv$switches) || !is.null(a$component_scale)) {
    ev <- ev & .block_active(a, target_keys) & .block_active(a, other_keys)
  }
  ev
}

# Declared check for whether competing blocks in the same split carry gates
# outside every target block's gate set (so conditional shares restrict beyond
# target inclusion alone).
# Model and estimand in `.block_active()`.
.share_has_competing_gate <- function(a, target_keys, denom_keys = names(a$mv$blocks)) {
  other_keys <- setdiff(denom_keys, target_keys)
  if (!length(target_keys) || !length(other_keys)) return(FALSE)
  key_gates <- function(k) {
    if (length(a$mv$gate_paths)) a$mv$gate_paths[[k]]
    else if (k %in% names(a$mv$switches)) unname(a$mv$switches[[k]])
    else character(0)
  }
  tgt_gates <- Reduce(intersect, lapply(target_keys, key_gates))
  any(vapply(other_keys, function(k) length(setdiff(key_gates(k), tgt_gates)) > 0L, logical(1L)))
}

# Model and estimand in `.block_active()`.
.scale_event <- function(a, keys) {
  if (!is.null(a$component_scale) && length(keys)) {
    roots <- Filter(function(root) any(root$blocks %in% keys), a$component_scale$roots)
    return(unname(vapply(roots, function(root) root$id, "")))
  }
  if (length(keys) && all(keys %in% names(a$mv$switches))) return(unique(unname(a$mv$switches[keys])))
  "tau"
}

# Model and estimand in `.prediction_geometry()`.
.prediction_variances <- function(a, newdata, tau) {
  geometry <- .prediction_geometry(a, newdata)
  weights <- .mv_weights(a, a$draws)
  keys <- names(a$mv$blocks)
  out <- setNames(vector("list", length(keys)), keys)
  for (j in seq_along(keys)) {
    index <- which(geometry$owner == j)
    sd <- .block_sd(tau, j)
    diagonal <- matrix(unlist(lapply(geometry$kernel[index], diag), use.names = FALSE), nrow = ncol(sd))
    shape <- weights[, index, drop = FALSE] %*% t(diagonal)
    if (any(shape < 0)) .invalid("Negative variance at a random design.")
    out[[j]] <- sd^2 * shape
  }
  out
}

# Model and estimand in `.prediction_geometry()`.
.new_random_scale <- function(a, newdata, tau) {
  if (!length(a$mv$blocks)) return(tau)
  if (!is.null(a$component_scale)) tau <- .prediction_scales(a, newdata)
  sqrt(Reduce("+", .prediction_variances(a, newdata, tau)))
}

# Model and estimand in `.prediction_geometry()`.
.scale_predictions <- function(a, newdata, probs, conditional) {
  variance <- .prediction_variances(a, newdata, .prediction_scales(a, newdata))
  groups <- .scale_groups(a)
  labels <- .component_labels(a$mv, names(groups))
  parts <- lapply(seq_along(groups), function(i) {
    keys <- groups[[i]]
    value <- sqrt(Reduce("+", variance[keys]))
    .estimate_result(a, value, sprintf("tau[%d]", seq_len(ncol(value))), paste0("scale/", labels[i]),
                     paste0("Scale Term Posterior Prediction (", labels[i], ")"), probs, conditional,
                     .block_active(a, keys))
  })
  .new_brma_samples_list(setNames(parts, labels))
}

# Draw every block afresh, with one shared value for repeated grouping
# labels. A structured block can have a draw-specific covariance shape.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint Gaussian innovations
#'
#' Samples new random contributions and supplies Gaussian noise to prediction.
#'
#' @section Model and estimand of fresh Gaussian rows:
#' Given a posterior draw and design, new independent blocks have laws
#' \eqn{N(0,D_j M_j D_j)} with diagonal SD matrices \eqn{D_j} and
#' \eqn{M_j=\sum_l h_{jl}K_{jl}} from `.prediction_geometry()`.
#' The marginal contribution is their joint rowwise sum.
#'
#' @section Derivation:
#' 1. For a single kernel take \eqn{\sqrt h} outside the draw. Otherwise
#'    take an orthonormal basis \eqn{Q} of the column space of all rescaled
#'    \eqn{K_{jl}} in each independent set of rows. Then
#'    \eqn{M_j=Q(\sum_l h_{jl}Q^TK_{jl}Q)Q^T}, and `.weighted_rows()` factors the
#'    inner matrix for all draws.
#' 2. For `root` \eqn{L} with \eqn{L^TL=M}, a row \eqn{z} of independent standard
#'    normals gives \eqn{\mathrm{Cov}((zL)^T)=L^TL}. Use diagonal SDs,
#'    Cholesky or \eqn{L=\Lambda_+^{1/2}Q_+^T} on the positive eigenspace.
#'    Multiply the result by `sd` and sum independent contributions.
#' 3. The same construction draws sampling noise for a supplied `V_new`.
#'    Variance vectors give diagonal matrices, lists give block diagonals
#'    and a shared loading gives \eqn{\mathrm{diag}(d)+ll^T}. SEs are
#'    the square roots of its diagonal.
#'
#' @section What must not change:
#' Preserve singular directions, repeated labels and cross-row dependence.
#' These draws never use the fitted effects. `.linked_effects()` does.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param geometry Group kernels and owners.
#' @param tau Shared or component scales.
#' @param sources Blocks to draw.
#' @return A draw by prediction matrix.
#' @noRd
.prediction_random <- function(a, geometry, tau, sources = seq_along(geometry$groups)) {
  weights <- .mv_weights(a, a$draws)
  result <- 0 * .block_sd(tau, 1L)
  for (j in sources) {
    index <- which(geometry$owner == j)
    result <- result + .block_innovation(geometry$kernel[index], weights[, index, drop = FALSE], .block_sd(tau, j))
  }
  result
}

# One draw of the contribution of a block for each posterior draw.
# Model and estimand in `.prediction_random()`.
.block_innovation <- function(kernels, weights, sd) {
  result <- 0 * sd
  pattern <- Reduce("+", lapply(kernels, abs))
  diagonal <- length(kernels) == 1L && all(pattern[row(pattern) != col(pattern)] == 0)
  for (rows in if (diagonal) list(seq_len(ncol(sd))) else .dependency_blocks(pattern)) {
    basis <- lapply(kernels, function(K) K[rows, rows, drop = FALSE])
    if (all(unlist(basis) == 0)) next
    if (length(kernels) == 1L) {
      shape <- sqrt(weights[, 1L]) * .gaussian_rows(nrow(sd), basis[[1L]])
    } else {
      # The kernels of a random slope have two dimensions for any number of rows.
      # The units of the predictors must not decide which dimensions count.
      space <- svd(do.call(cbind, lapply(basis, function(K) K / max(abs(K), .Machine$double.xmin))), nv = 0L)
      axes <- space$u[, space$d > 1e-12 * space$d[1L], drop = FALSE]
      shape <- tcrossprod(.weighted_rows(lapply(basis, function(K) crossprod(axes, K %*% axes)), weights), axes)
    }
    result[, rows] <- sd[, rows, drop = FALSE] * shape
  }
  result
}

# One Gaussian row per draw with covariance sum_j weights[draw, j] * kernels[[j]].
# Runs the Cholesky factorization for all draws at once. Each draw starts with the coordinate
# that has the largest remaining variance, which keeps singular covariances accurate.
# Model and estimand in `.prediction_random()`.
.weighted_rows <- function(kernels, weights) {
  size <- ncol(kernels[[1L]])
  n <- nrow(weights)
  # Bound the memory of the covariances.
  batch <- max(1, floor(2e7 / size^2))
  if (n > batch) {
    sets <- split(seq_len(n), ceiling(seq_len(n) / batch))
    return(do.call(rbind, lapply(sets, function(i) .weighted_rows(kernels, weights[i, , drop = FALSE]))))
  }
  variance <- tcrossprod(weights, matrix(vapply(kernels, diag, numeric(size)), size))
  root <- .pivoted_roots(variance, function(pivot) {
    Reduce("+", Map(function(K, l) weights[, l] * K[pivot, , drop = FALSE], kernels, seq_along(kernels)))
  }, drop(abs(weights) %*% vapply(kernels, function(K) max(abs(K)), numeric(1L))))
  result <- matrix(0, n, size)
  for (l in seq_len(size)) result <- result + root[, , l] * stats::rnorm(n)
  result
}

# Pivoted Cholesky factors of one covariance matrix per draw, as a draw by coordinate by step array.
# `row_of()` returns the row of each covariance that belongs to a vector of pivots, and `size` bounds its entries.
# Without `size`, steps at the end that are zero in every draw are dropped.
# Model and estimand in `.prediction_random()`.
.pivoted_roots <- function(variance, row_of, size = NULL) {
  n <- nrow(variance)
  root <- array(0, c(n, ncol(variance), ncol(variance)))
  # Rounding error of the entries of the covariance
  limit <- 1e-12 * if (is.null(size)) apply(variance, 1L, max) else size
  rank <- 0L
  for (step in seq_len(ncol(variance))) {
    if (any(variance < -100 * limit)) .invalid("Prediction covariance must be positive semidefinite.")
    pivot <- max.col(variance, ties.method = "first")
    largest <- variance[cbind(seq_len(n), pivot)]
    if (all(largest <= limit)) break
    column <- matrix(row_of(pivot), n)
    for (l in seq_len(step - 1L)) column <- column - root[, , l] * root[cbind(seq_len(n), pivot, l)]
    column <- column * ifelse(largest > limit, 1 / sqrt(abs(largest)), 0)
    root[, , step] <- column
    variance <- variance - column^2
    rank <- step
  }
  if (is.null(size)) root[, , seq_len(rank), drop = FALSE] else root
}

# Matrix L returns jointly Gaussian rows Z %*% L with the requested
# covariance, including deterministic coordinates of singular designs.
# Model and estimand in `.prediction_random()`.
.prediction_root <- function(M) {
  k <- ncol(M)
  if (!is.matrix(M) || !is.numeric(M) || nrow(M) != k || !k || any(!is.finite(M)) ||
      any(diag(M) < 0)) .invalid("Supply a finite covariance matrix with nonnegative variances.")
  if (any(abs(M - t(M)) > 1e-10 * max(diag(M)))) .invalid("Prediction covariance must be symmetric.")
  M <- (M + t(M)) / 2
  root <- tryCatch(chol(M), error = function(e) NULL)
  if (!is.null(root)) return(root)
  eig <- eigen(M, symmetric = TRUE)
  if (min(eig$values) < -max(abs(eig$values)) * k * 10 * .Machine$double.eps) {
    .invalid("Prediction covariance must be positive semidefinite.")
  }
  keep <- eig$values > 0
  sqrt(eig$values[keep]) * t(eig$vectors[, keep, drop = FALSE])
}

# Model and estimand in `.prediction_random()`.
.gaussian_rows <- function(n, M) {
  if (all(M[row(M) != col(M)] == 0)) {
    if (any(diag(M) < 0)) .invalid("Negative predictive sampling variance.")
    return(sweep(matrix(stats::rnorm(n * ncol(M)), n), 2L, sqrt(diag(M)), "*"))
  }
  root <- .prediction_root(M)
  matrix(stats::rnorm(n * nrow(root)), n) %*% root
}

# Model and estimand in `.prediction_random()`.
.gaussian_sample <- function(cov) drop(.gaussian_rows(1L, cov))

# Condition a diagonal random effect against a shared sampling error
# without a dense solve per draw. Conditional on the common innovation
# the effects are independent, with a second variance term for uncertainty
# about that innovation.
# Model and estimand in `.gaussian_update()`.
.rank_one_conditional <- function(plan, tau, base, residual, simulate) {
  scale <- t(tau)
  G <- plan$kernel * scale^2
  M <- plan$diagonal + G
  score <- .rank_one_solve(plan, scale, t(residual))
  center <- base + t(G * score)
  gain <- G / M
  independent <- gain * plan$diagonal
  information <- 1 + colSums(plan$loading^2 / M)
  shared <- sweep(plan$loading * gain, 2L, sqrt(information), "/")
  if (!simulate) return(list(mean = center, variance = t(independent + shared^2)))
  innovation <- t(shared) * stats::rnorm(nrow(base))
  center <- center + innovation + sqrt(t(independent)) * stats::rnorm(length(base))
  list(mean = center, variance = matrix(0, nrow(base), ncol(base)))
}

# Conditional Gaussian update used for known sampling covariance, retained
# selection sources, and cluster effects. Keep the two uncertainty terms
# separate to avoid subtracting nearly equal posterior variances.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Conditional Gaussian innovation
#'
#' Updates integrated effects for prediction and selection reconstruction.
#'
#' @section Model and estimand of conditional Gaussian effects:
#' Let \eqn{r=u+e}, \eqn{u\sim N(0,G)} and \eqn{e\sim N(0,V)} independently.
#' Return the mean and marginal variances of \eqn{u\mid r}, or a joint draw.
#'
#' @section Derivation:
#' 1. Put \eqn{A=G(G+V)^{-1}} (`gain`). The innovation \eqn{u-Ar} has
#'    covariance \eqn{G-A(G+V)=0} with \eqn{r}, hence is independent of it.
#'    Its covariance is
#'    \deqn{C=(I-A)G(I-A)^T+AVA^T=G-AG.}
#' 2. Use `shift` \eqn{Ar} and compute the diagonal by rowwise inner products.
#'    For simulation add \eqn{(I-A)u'-Ae'} from fresh independent draws.
#'    The remaining variance is then zero.
#' 3. For diagonal \eqn{G} and \eqn{V=\mathrm{diag}(d)+ll^T}, condition first
#'    on the common standard normal error. With \eqn{M_i=G_{ii}+d_i},
#'    its posterior precision is `information` \eqn{q=1+\sum_i l_i^2/M_i}.
#'    At fixed common error the scalar gain is \eqn{k_i=G_{ii}/M_i} and
#'    conditional variance \eqn{k_i d_i}. Integrating that error adds
#'    \eqn{ss^T} with `shared` \eqn{s_i=k_i l_i/\sqrt q}. A common sign reversal
#'    of this centered innovation preserves its joint law. The mean uses
#'    the same solve as `.mv_random_shifts()`.
#'
#' @section What must not change:
#' A single shared innovation per draw preserves conditional correlation.
#' Keep both covariance terms even when one is small.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/prediction.wl`
#' * `tests/testthat/test-maths-prediction.R`
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param G,V Latent and sampling covariance.
#' @param residual Observed minus expected outcome.
#' @param draw Posterior index.
#' @param simulate Generate a realization.
#' @param error Optional independent sampling innovation.
#' @return Shift and remaining marginal variances.
#' @noRd
.gaussian_update <- function(G, V, residual, draw, simulate, error = NULL) {
  gain <- G %*% .precision(G + V, draw)
  complement <- diag(ncol(G)) - gain
  shift <- drop(gain %*% residual)
  if (simulate) {
    effect <- .gaussian_sample(G)
    if (is.null(error)) error <- .gaussian_sample(V)
    shift <- shift + drop(complement %*% effect - gain %*% error)
    variance <- numeric(ncol(G))
  } else {
    variance <- rowSums((gain %*% V) * gain) + rowSums((complement %*% G) * complement)
    if (any(!is.finite(variance) | variance < 0)) .unsupported("Unresolved conditional variance")
  }
  list(shift = shift, variance = variance)
}

# Condition on each draw's retained latent coordinates. For a known V,
# add a joint Gaussian innovation to the conditional mean.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Latent uncertainty at fitted rows
#'
#' Constructs fitted true effects and new estimates in fitted clusters for prediction.
#'
#' @section Model and estimand of fitted truth:
#' Given the posterior row and retained effects, write \eqn{y_i=c_i+u_i+e_i}
#' with independent \eqn{u_i\sim N(0,h_i)} and sampling variance \eqn{s_i^2}.
#' Estimate depth conditions on the fitted observation. Cluster depth
#' predicts a fresh \eqn{u_i} with the fitted cluster contribution retained.
#'
#' @section Derivation:
#' 1. After retaining the cluster, `within` is \eqn{\sqrt{h_i}}. For
#'    cluster depth return this variance around `center`. For fitted
#'    counts use the sampled standardized effect times `within`.
#' 2. For Gaussian estimates, normalize
#'    \eqn{N(u_i;0,h_i)N(y_i;c_i+u_i,s_i^2)} over \eqn{u_i}. A likelihood
#'    weight repeats the pair \eqn{(u_i,e_i)}, so it does not enter here.
#'    The exponent depends on \eqn{u_i} through
#'    \deqn{-\frac{h_i+s_i^2}{2h_i s_i^2}\left[u_i-\frac{h_i(y_i-c_i)}{h_i+s_i^2}\right]^2.}
#'    Thus `gain` is \eqn{h_i/(h_i+s_i^2)} and remaining variance is
#'    `gain` times \eqn{s_i^2}, also valid at \eqn{h_i=0} by continuity.
#' 3. For known covariance use the innovation of `.gaussian_update()` for all
#'    draws at once through `.covariance_shift()`, its scalar or
#'    shared-error form, or `C_rm_mv_cond_moments` for moments.
#'    Selection uses `.reconstruct_selection()` or `.selection_cluster()`.
#'    `.true_draws()` adds independent noise only for remaining variances.
#'
#' @section What must not change:
#' Subtract the unadjusted center from observations. A conditional mean
#' alone omits latent posterior uncertainty. The sampling variance is never
#' divided by a likelihood weight.
#'
#' @section Decisions:
#' 2026-12-31-weights-repeat-estimate-effects
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-parity.R`
#' * `tests/testthat/test-selection-predictions.R`
#' * `tests/testthat/test-maths-prediction.R`
#'
#' @param a Prepared analysis.
#' @param bias_adjusted Remove regression bias in output.
#' @param depth Estimate or cluster.
#' @param simulate Sample correlated innovations.
#' @return Centers and remaining marginal variances.
#' @noRd
.conditional_effect_moments <- function(a, bias_adjusted = FALSE, depth = "estimate", simulate = FALSE) {
  if (!depth %in% c("estimate", "cluster")) .invalid("Expected estimate or cluster conditioning.")
  if (depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster depth requires a model fitted with cluster.")
  }
  if (!is.null(a$selection)) {
    if (depth == "estimate") return(.fitted_selection(a, bias_adjusted, simulate))
    cluster <- .selection_cluster(a, bias_adjusted, simulate)
    cluster$variance <- cluster$variance + .within(a, a$draws, .tau_draws(a))^2
    return(cluster)
  }
  tau <- .prediction_scales(a)
  location <- .location(a)
  observed <- .observed_location(a, location)
  base <- if (bias_adjusted) location else observed
  if (depth == "estimate" && !is.null(a$V) && !.selected(a)) {
    weights <- .mv_weights(a, a$draws)
    result <- base
    variance <- matrix(0, nrow(base), ncol(base))
    delta <- sweep(-observed, 2L, a$y, "+")
    if (!length(a$mv$kernel)) return(list(mean = result, variance = variance))
    if (!is.null(a$mv$rank_one)) return(.rank_one_conditional(a$mv$rank_one, .block_sd(tau, 1L), base, delta, simulate))
    singleton <- lengths(a$mv$partition) == 1L
    if (any(singleton)) {
      rows <- unlist(a$mv$partition[singleton], use.names = FALSE)
      latent <- .row_scale(a)[, rows, drop = FALSE]^2
      sampling <- diag(a$V)[rows]
      total <- sweep(latent, 2L, sampling, "+")
      if (any(total <= 0)) .unsupported("A zero marginal variance for a fitted observation")
      gain <- latent / total
      result[, rows] <- base[, rows, drop = FALSE] + gain * delta[, rows, drop = FALSE]
      variance[, rows] <- sweep(gain, 2L, sampling, "*")
    }
    if (any(!singleton) && !simulate) {
      storage.mode(base) <- "double"
      storage.mode(delta) <- "double"
      storage.mode(weights) <- "double"
      owner <- if (is.list(tau)) as.integer(.block_owner(a)) else NULL
      part_multi <- lapply(a$mv$partition[!singleton], as.integer)
      res_cpp <- .Call(
        C_rm_mv_cond_moments,
        base, delta, a$V, a$mv$kernel, weights, tau, owner, part_multi
      )
      if (is.list(res_cpp) && !is.null(res_cpp$error)) {
        if (identical(res_cpp$error, "precision")) .precision_unavailable(res_cpp$draw, res_cpp$value)
        .unsupported("Unresolved conditional variance")
      }
      multi_rows <- unlist(a$mv$partition[!singleton], use.names = FALSE)
      result[, multi_rows] <- res_cpp$mean[, multi_rows, drop = FALSE]
      variance[, multi_rows] <- res_cpp$variance[, multi_rows, drop = FALSE]
      return(list(mean = result, variance = variance))
    }
    if (any(!singleton)) {
      parts <- a$mv$partition[!singleton]
      rows <- unlist(parts, use.names = FALSE)
      geometry <- .prediction_geometry(a, NULL)
      geometry$kernel <- lapply(geometry$kernel, function(K) K[rows, rows, drop = FALSE])
      scales <- if (is.list(tau)) lapply(tau, function(sd) sd[, rows, drop = FALSE]) else tau[, rows, drop = FALSE]
      sds <- lapply(seq_along(geometry$groups), function(j) .block_sd(scales, j))
      V <- a$V[rows, rows, drop = FALSE]
      effect <- .prediction_random(a, geometry, scales)
      residual <- delta[, rows, drop = FALSE] - effect - .gaussian_rows(nrow(base), V)
      active <- which(Reduce("|", lapply(seq_along(geometry$owner), function(l) weights[, l] != 0 & rowSums(sds[[geometry$owner[l]]]) > 0)))
      if (length(active)) {
        effect[active, ] <- effect[active, , drop = FALSE] + .covariance_shift(
          residual[active, , drop = FALSE], V, geometry$kernel, weights[active, , drop = FALSE],
          lapply(sds, function(sd) sd[active, , drop = FALSE]), geometry$owner,
          split(seq_along(rows), rep(seq_along(parts), lengths(parts))), active, seq_along(rows))
      }
      result[, rows] <- base[, rows, drop = FALSE] + effect
    }
    return(list(mean = result, variance = variance))
  }
  center <- .cluster_location(a, a$draws, base, tau)
  within <- .within(a, a$draws, tau)
  if (depth == "cluster") return(list(mean = center, variance = within^2))
  if (a$family != "normal") {
    truth <- center + within * a$draws[, .auxiliary_names(a, "theta"), drop = FALSE]
    return(list(mean = truth, variance = 0 * truth))
  }
  variance <- a$se^2
  gain <- within^2 / sweep(within^2, 2L, variance, "+")
  residual <- sweep(-.cluster_location(a, a$draws, observed, tau), 2L, a$y, "+")
  list(mean = center + gain * residual, variance = sweep(gain, 2L, variance, "*"))
}

# Model and estimand in `.conditional_effect_moments()`.
.true_draws <- function(a, bias_adjusted = TRUE) {
  result <- .conditional_effect_moments(a, bias_adjusted, simulate = TRUE)
  if (all(result$variance == 0)) return(result$mean)
  result$mean + sqrt(result$variance) * stats::rnorm(length(result$mean))
}

# Resolve names at the same time as the reported quantity. Row labels
# correspond to predictions, while pooled draws name a single quantity.
# Model and estimand in `predict.brma()`.
.prediction <- function(a, values, keep, probs, target, pooled, cluster, conditional, as_measure,
                        output_measure, transform) {
  type <- target$type
  depth <- target$conditioning_depth
  values <- values[keep, , drop = FALSE]
  chains <- if (conditional) rep(1L, sum(keep)) else a$chain
  component <- switch(type, terms = "location", scale = "scale", location = "location",
                      estimate = "estimate", response = "response")
  prefix <- switch(type, terms = "mu", scale = "tau", response = "yi", estimate = "theta",
                   location = if (cluster) "mu_cluster" else if (depth == "estimate") "theta" else "mu")
  title <- switch(type,
    terms = "Location Term Posterior Prediction",
    scale = "Scale Term Posterior Prediction",
    location = if (cluster) {
      if (pooled) "Cluster-Level Posterior Prediction" else "Cluster-Level Fitted Location"
    } else if (depth != "estimate") "Location Term Posterior Prediction" else
      "True Effects (BLUPs)",
    estimate = "True Effect Posterior Prediction",
    response = if (!is.null(a$selection) && depth == "estimate" && !target$new_rows) {
      "Fitted True-Effect Replication Posterior Prediction"
    } else if (a$family == "normal") "Observations Posterior Prediction" else
      if (as_measure) "Observed Effect-Size Estimator Posterior Prediction" else "Observed Counts Posterior Prediction"
  )
  if (pooled) title <- paste("Aggregated", title)
  if (as_measure && type != "scale") title <- .effect_title(title, a$measure, output_measure, transform)
  if (conditional) title <- paste("Conditional", title)
  # Raw arm draws already carry their alternating ai/ci or x1i/x2i names.
  if (as_measure) colnames(values) <- if (pooled) prefix else paste0(prefix, "[", seq_len(ncol(values)), "]")
  rownames(values) <- NULL
  .new_brma_samples(values, chains, probs, component = component, title = title)
}

.prediction_data <- function(newdata) {
  if (is.null(newdata) || isTRUE(newdata)) return(newdata)
  if (!is.data.frame(newdata)) {
    if (!is.list(newdata) || is.null(names(newdata)) || any(!nzchar(names(newdata))) ||
        anyDuplicated(names(newdata))) .invalid("Supply a data frame or a named prediction list.")
    size <- lengths(newdata)
    if (!length(size) || any(!size %in% c(1L, max(size)))) .invalid("New data columns have incompatible sizes.")
    newdata <- tryCatch(as.data.frame(newdata, optional = TRUE),
                        error = function(e) .invalid("Supply one value per prediction row."))
  }
  if (!nrow(newdata) || anyDuplicated(names(newdata)) || anyNA(names(newdata)) ||
      any(!nzchar(names(newdata)))) .invalid("Supply nonempty prediction data with distinct column names.")
  newdata
}

# Model and estimand in `.prediction_random()`.
.prediction_covariance <- function(value, n) {
  if (inherits(value, "known_v_factor")) {
    factor <- known_v_factor(value$diagonal, value$loading)
    if (length(factor$diagonal) != n) .invalid("Invalid dimensions of V_new.")
    value <- diag(factor$diagonal, n) + tcrossprod(factor$loading)
  } else if (is.list(value)) {
    if (!length(value) || !all(vapply(value, function(block) {
      is.matrix(block) && is.numeric(block) && nrow(block) > 0L && nrow(block) == ncol(block)
    }, logical(1)))) .invalid("Supply square numeric covariance blocks for V_new.")
    sizes <- vapply(value, nrow, integer(1L))
    if (sum(sizes) != n) .invalid("Invalid dimensions of V_new blocks.")
    M <- matrix(0, n, n)
    last <- 0L
    for (j in seq_along(value)) {
      rows <- last + seq_len(sizes[j])
      M[rows, rows] <- value[[j]]
      last <- last + sizes[j]
    }
    value <- M
  } else if (is.numeric(value) && is.null(dim(value)) && length(value) == n) value <- diag(value, n)
  if (!is.numeric(value) || !identical(dim(value), c(n, n))) .invalid("Invalid dimensions of V_new.")
  M <- matrix(as.numeric(value), n, n)
  .prediction_root(M)
  (M + t(M)) / 2
}

# Model and estimand in `.prediction_random()`.
.prediction_se <- function(data, V, measure) {
  known <- if (!is.null(V)) diag(V)
  .gaussian_domain(known, "diag(V_new)", measure, allow_zero = TRUE)
  for (id in c("vi", "sei")) {
    x <- data[[id]]
    if (is.null(x)) next
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != nrow(data)) {
      .invalid("Supply one numeric sampling uncertainty per prediction row.")
    }
    .gaussian_domain(x, id, measure, allow_zero = TRUE)
    if (!is.null(known)) {
      reference <- if (id == "vi") known else sqrt(known)
      if (anyNA(x) || any(abs(x - reference) > .Machine$double.eps * pmax(x, reference))) {
        .invalid("New sampling errors must agree with diag(V_new).")
      }
    }
  }
  if (!is.null(known)) return(sqrt(known))
  if (is.null(data[["vi"]]) && is.null(data[["sei"]])) .invalid("Supply newdata with sei or vi.")
  se <- .gaussian_se(data[["vi"]], data[["sei"]])
  if (anyNA(se)) .invalid("Supply sei or vi for every prediction row.")
  se
}

# Model and estimand in `predict.brma()`.
.prediction_context <- function(a, data, type, adjusted, V_new, new_groups = NULL, fresh = TRUE, quiet = FALSE) {
  explicit <- is.data.frame(data)
  gaussian <- a$family == "normal"
  response <- gaussian && type == "response"
  selected <- !adjusted && .selected(a) && type %in% c("estimate", "response")
  shift <- !adjusted && type != "scale" && any(a$bias$kind %in% c("PET", "PEESE"))
  needs_error <- response || selected || shift
  if (isTRUE(data) && type == "response") .invalid("Response prediction needs individual observation rows.")
  if (isTRUE(data) && selected) .invalid("A selected prediction requires an observation-level sampling error.")
  if (!is.null(V_new) && (!explicit || is.null(a$V) || !(response || selected))) {
    .invalid("Use V_new only for explicit sampling-dependent predictions from known-V models.")
  }
  bias <- a$bias
  se <- a$se
  V <- if (!explicit && response) .sampling_cov(a)
  if (explicit && gaussian && needs_error) {
    n <- nrow(data)
    if (selected || shift) {
      exempt <- data[["bias_exempt"]]
      if (is.null(exempt) && any(bias$exempt)) .invalid("Supply bias_exempt for each new prediction.")
      if (is.null(exempt)) exempt <- rep(FALSE, n)
      if (!is.logical(exempt) || !is.null(dim(exempt)) || anyNA(exempt) || length(exempt) != n) {
        .invalid("Supply one logical bias_exempt flag per prediction.")
      }
      bias$exempt <- exempt
    }
    if (needs_error && !is.null(a$V) && (response || selected) && is.null(V_new)) {
      .invalid("Supply V_new for the new known-V prediction rows.")
    }
    if (!is.null(V_new)) V <- .prediction_covariance(V_new, n)
    se <- .prediction_se(data, V, a$measure)
    if (!is.null(V)) {
      # Only a declared covariance supplies both columns. A variance
      # inferred from a single SE column cannot fill a missing moderator.
      data$sei <- se
      data$vi <- diag(V)
    } else if (response || selected) V <- diag(se^2, n)
    if (selected && any(se <= 0 & !bias$exempt)) .invalid("Selection requires positive sampling errors.")
  }
  if (explicit && selected && all(bias$exempt)) selected <- FALSE
  joint <- selected && (!is.null(a$selection) || (explicit && !is.null(a$V)))
  list(data = data, bias = bias, se = se, V = V, selected = selected, joint = joint, shift = shift,
       new_groups = new_groups, fresh = fresh, quiet = quiet)
}

# Model and estimand in `predict.brma()`.
.prediction_cluster <- function(a, data) {
  if (is.null(data)) return(a$cluster)
  if (!is.null(a$mv$between)) {
    key <- names(a$mv$blocks)[a$mv$between]
    return(as.integer(.prediction_group(a$mv$prediction_groups[[key]], data)))
  }
  ids <- .cluster_identifiers(a, data)
  if (is.null(ids)) return(seq_len(nrow(data)))
  group <- .prediction_group(list(columns = "cluster"), data.frame(cluster = ids))
  match(group, unique(group))
}

# The fitted column, or the column `cluster` without it.
# Model and estimand in `predict.brma()`.
.cluster_identifiers <- function(a, data) {
  ids <- if (!is.null(a$cluster_variable)) data[[a$cluster_variable]]
  if (is.null(ids)) ids <- data[["cluster"]]
  if (!is.null(ids) && (!is.atomic(ids) || !is.null(dim(ids)))) .invalid("Invalid cluster identifiers.")
  ids
}

# Model and estimand in `.count_response()`.
.new_count_sizes <- function(a, newdata) {
  if (is.null(newdata)) return(a$counts[c("n1", "n2")])
  n <- nrow(newdata)
  bin <- a$family == "binomial"
  sizes <- list()
  for (j in 1:2) {
    key <- if (bin) c("n1i", "n2i")[j] else c("t1i", "t2i")[j]
    observed <- if (bin) c("ai", "ci")[j] else c("x1i", "x2i")[j]
    complement <- c("bi", "di")[j]
    size <- newdata[[key]]
    events <- newdata[[observed]]
    if (!is.null(events)) events <- .numeric_rows(events, n, observed, counts = TRUE)
    if (bin && !is.null(newdata[[complement]])) {
      other <- .numeric_rows(newdata[[complement]], n, complement, counts = TRUE)
      if (is.null(events)) .invalid("Supply events with the corresponding non-events.")
      if (is.null(size)) size <- events + other
      if (!is.numeric(size) || anyNA(size) || any(size != events + other)) .invalid("Cell counts disagree with totals.")
    }
    size <- .numeric_rows(size, n, key, positive = TRUE, counts = bin)
    if (bin && !is.null(events) && any(events > size)) .invalid("Events exceed the number of trials.")
    sizes[[paste0("n", j)]] <- size
  }
  sizes
}

# Resolve the same retained and integrated Gaussian sources on new rows.
# The publication identifier only links rows when a best-result rule is
# active. An ordinary product rule needs no extra grouping column.
# Model and estimand in `.selection_predict()`.
.selection_for_prediction <- function(a, context, geometry = NULL) {
  data <- context$data
  if (is.null(data)) return(a)
  n <- nrow(data)
  target <- list(y = numeric(n), se = context$se, weights = NULL, bias = context$bias,
                 raw_data = data, mv = a$mv, cluster = NULL, V = NULL)
  event <- a$selection
  if (is.null(event)) {
    # A formerly diagonal sampling design can acquire joint dependence
    # through V_new or through repeated grouping labels. Retain the
    # fitted roles while resolving the new covariance graph.
    event <- .selection_plan(a$bias, a$raw_data, a$V, a$se, a$mv, a$cluster,
                             a$selection_control, NULL, force = TRUE,
                             scale = a$scale, component_scale = a$component_scale,
                             priors = a$priors, nulls = a$nulls)
  }
  event$known <- context$V
  if (is.null(a$mv)) {
    event$kernels <- list(diag(n))
    if (a$multilevel) {
      target$cluster <- if (is.null(geometry)) .prediction_cluster(a, data) else geometry$cluster
      event$kernels[[2L]] <- outer(target$cluster, target$cluster, "==") * 1
      if (!is.null(geometry)) event$kernels[[2L]] <- event$kernels[[2L]] * outer(!geometry$linked, !geometry$linked)
      target$cluster_kernel <- event$kernels[[2L]]
    }
  } else {
    target$V <- context$V
    if (is.null(geometry)) geometry <- .prediction_geometry(a, data)
    target$mv$terms <- geometry$groups
    target$mv$kernel <- geometry$kernel
    target$mv$blocks <- if (!is.null(geometry$blocks)) geometry$blocks else lapply(names(geometry$groups), function(key) {
      spec <- a$mv$prediction_groups[[key]]
      .group_kernel(geometry$groups[[key]], spec$R, spec$scaling)
    })
    names(target$mv$blocks) <- names(geometry$groups)
    network <- Reduce("+", lapply(geometry$kernel, abs), init = abs(context$V))
    target$mv$partition <- .dependency_blocks(network)
    event$kernels <- geometry$kernel
  }
  # A conditioned error may cross publication groups. It still has to
  # be generated jointly before the publication event is sampled.
  network <- Reduce("+", lapply(event$kernels[event$integrated], abs), init = matrix(0, n, n))
  if (!event$sampling) network <- network + abs(context$V)
  groups <- seq_len(n)
  if (any(event$best) && any(!target$bias$exempt)) {
    key <- event$publication_variable
    if (!is.null(key)) {
      ids <- data[[key]]
      if (!is.atomic(ids) || !is.null(dim(ids)) || length(ids) != n || anyNA(ids)) {
        .invalid(paste("Supply the publication grouping variable", key, "in newdata."))
      }
      groups <- match(ids, unique(ids))
    } else if (a$multilevel) groups <- target$cluster
    if (any(network[outer(groups, groups, "!=")] != 0)) {
      .invalid("A covariance dependency crosses the new publication groups.")
    }
    network <- network + outer(groups, groups, "==")
  }
  event$publication_groups <- groups
  event$partition <- .dependency_blocks(network + abs(context$V))
  event$coef_factor <- NULL
  event$retained_blocks <- NULL
  target$selection <- event
  target
}

# Conditional reconstruction is after selection. Given the realized y,
# the selection probabilities cancel. Likelihood weights repeat the integrated
# effects together with the sampling error, so V is never divided by them.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reconstruction after publication
#'
#' Recovers fitted and simulated truth or individual block means after observing the response.
#'
#' @section Model and estimand of selection reconstruction:
#' Condition on a posterior row and retained sources. Let \eqn{u\sim N(0,G)}
#' be the sum of integrated effects and \eqn{y=c+u+e} with independent
#' sampling error \eqn{e\sim N(0,V)}. Selection weights the joint law by
#' \eqn{W(y)/E[W(Y)]}. The target is the law of the truth given \eqn{y}.
#'
#' @section Derivation:
#' 1. At fixed \eqn{y} both weight and normalizer cancel from the conditional
#'    ratio. Form `residual` \eqn{r=y-c} using `frame`'s observed location.
#'    A retained sampling error is already in \eqn{c}, so the missing total
#'    is exactly \eqn{r}, and \eqn{G^+} replaces \eqn{(G+V)^{-1}} in the blocks. Likelihood weights leave the law unchanged, as in
#'    `.conditional_effect_moments()`.
#' 2. For \eqn{G=\sum G_j}, the mean contribution of integrated block \eqn{j} is
#'    \eqn{G_j(G+V)^{-1}r}. Add retained parts unchanged. The compiled scores
#'    and moments use this same system on active rows. For the total
#'    use `.gaussian_update()` with `base` set to the requested bias scale.
#'    To sample the separate blocks, draw \eqn{u'_j\sim N(0,G_j)} and
#'    \eqn{e'\sim N(0,V)} and use \eqn{u'_j+G_j(G+V)^{-1}(r-\sum_k u'_k-e')} as in
#'    `.mv_random_shifts()`.
#' 3. For cluster prediction retain a sampled cluster or project only its
#'    covariance `C` against `N`, the remaining sampling and integrated
#'    estimate covariance. When `N` vanishes the residual fixes the cluster.
#'
#' @section What must not change:
#' Keep the supplied posterior rows. Never select again when reconstructing
#' truth at a given response. Never divide `V` by a likelihood weight.
#'
#' @section Decisions:
#' 2026-12-31-weights-repeat-estimate-effects
#'
#' @section Checks:
#' * `tests/testthat/test-selection-predictions.R`
#' * `tests/testthat/test-maths-prediction.R`
#'
#' @param a Prepared analysis.
#' @param frame Conditional Gaussian sources.
#' @param y Realized outcomes.
#' @param adjusted Remove regression bias.
#' @param simulate Sample latent uncertainty.
#' @param decompose Return separate block contributions.
#' @return Conditional moments or contributions.
#' @noRd
.reconstruct_selection <- function(a, frame, y, adjusted, simulate = FALSE,
                                   decompose = FALSE) {
  sampled_error <- frame$sampled_error
  base <- if (adjusted) frame$latent_location else frame$mean
  residual <- y - frame$location
  variance <- matrix(0, nrow(base), ncol(base))
  output <- base
  if (decompose) {
    keys <- a$selection$keys
    parts <- setNames(lapply(keys, function(key) {
      retained <- frame$retained_blocks[[key]]
      if (is.null(retained)) variance else retained
    }), keys)
  }
  if (!is.null(sampled_error) && !decompose) {
    return(list(mean = base + residual, variance = variance))
  }
  V <- frame$V
  if (!is.null(sampled_error)) V <- matrix(0, ncol(base), ncol(base))
  if (decompose && simulate) {
    # Shift one draw from the prior to the observed residual.
    for (key in names(parts)) {
      block <- frame$G_blocks[[key]]
      if (is.null(block) || !length(block$kernels)) next
      effect <- Reduce("+", lapply(unique(block$index), function(j) {
        columns <- block$index == j
        .block_innovation(block$kernels[columns], block$weights[, columns, drop = FALSE], block$roots[[j]])
      }))
      parts[[key]] <- effect
      residual <- residual - effect
    }
    if (any(V != 0)) residual <- residual - .gaussian_rows(nrow(residual), V)
  }
  if (is.null(sampled_error) && (decompose || !simulate) && inherits(frame$G, "selection_covariances") &&
      !is.null(a$selection$partition) && all(frame$G$fixed == 0)) {
    g_sc <- frame$G
    n_rows <- nrow(base)
    active <- rep(FALSE, n_rows)
    for (j in seq_along(g_sc$kernels)) {
      if (!any(g_sc$kernels[[j]] != 0)) next
      active <- active | (g_sc$weights[, j] != 0 & rowSums(g_sc$roots[[g_sc$index[j]]] != 0) > 0L)
    }
    active_i <- which(active)
    if (!length(active_i)) {
      return(if (decompose) parts else list(mean = output, variance = variance))
    }
    V_d <- V
    storage.mode(V_d) <- "double"
    kernels <- lapply(g_sc$kernels, function(km) { if (!is.double(km)) storage.mode(km) <- "double"; km })
    w_sub <- g_sc$weights[active_i, , drop = FALSE]
    storage.mode(w_sub) <- "double"
    roots_sub <- lapply(g_sc$roots, function(rm) {
      x <- rm[active_i, , drop = FALSE]
      storage.mode(x) <- "double"
      x
    })
    idx_i <- as.integer(g_sc$index)
    if (decompose) {
      for (rows in a$selection$partition) {
        res_b <- residual[active_i, rows, drop = FALSE]
        storage.mode(res_b) <- "double"
        score_b <- .Call(
          C_rm_mv_block_score,
          res_b, V_d, kernels, w_sub, roots_sub, idx_i, as.integer(rows)
        )
        if (is.list(score_b) && identical(score_b$error, "precision")) {
          .precision_unavailable(active_i[score_b$draw], score_b$value)
        }
        for (key in names(parts)) {
          gb <- frame$G_blocks[[key]]
          if (is.null(gb) || !length(gb$kernels)) next
          for (j in seq_along(gb$kernels)) {
            sd_j <- gb$roots[[gb$index[j]]][active_i, rows, drop = FALSE]
            w_j <- gb$weights[active_i, j]
            shape_j <- gb$kernels[[j]][rows, rows, drop = FALSE]
            parts[[key]][active_i, rows] <- parts[[key]][active_i, rows, drop = FALSE] +
              sd_j * w_j * ((sd_j * score_b) %*% shape_j)
          }
        }
      }
      return(parts)
    }
    base_sub <- base[active_i, , drop = FALSE]
    storage.mode(base_sub) <- "double"
    res_sub <- residual[active_i, , drop = FALSE]
    storage.mode(res_sub) <- "double"
    part <- lapply(a$selection$partition, as.integer)
    res_cpp <- .Call(
      C_rm_mv_cond_moments,
      base_sub, res_sub, V_d, kernels, w_sub, roots_sub, idx_i, part
    )
    if (is.list(res_cpp) && !is.null(res_cpp$error)) {
      if (identical(res_cpp$error, "precision")) .precision_unavailable(active_i[res_cpp$draw], res_cpp$value)
      .unsupported("Unresolved conditional variance")
    }
    output[active_i, ] <- res_cpp$mean
    variance[active_i, ] <- res_cpp$variance
    return(list(mean = output, variance = variance))
  }
  if (decompose && !is.null(sampled_error)) {
    sets <- .dependency_blocks(Reduce("+", lapply(frame$G$kernels, abs), matrix(0, ncol(base), ncol(base))))
  }
  for (i in seq_len(nrow(base))) {
    G <- frame$G[[i]]
    if (!any(G != 0)) next
    if (decompose && !is.null(sampled_error) && sum(a$selection$source_roles == "integrate") == 1L) {
      index <- which(a$selection$source_roles == "integrate")
      parts[[index]][i, ] <- parts[[index]][i, ] + residual[i, ]
      next
    }
    if (decompose) {
      # Retained sampling errors give a residual in the column space of G.
      score <- if (is.null(sampled_error)) .precision(G + V, i) %*% residual[i, ] else .support_solve(G, residual[i, ], sets)
      for (key in names(parts)) {
        block <- frame$G_blocks[[key]][[i]]
        if (!is.null(block)) parts[[key]][i, ] <- parts[[key]][i, ] + drop(block %*% score)
      }
    } else {
      update <- .gaussian_update(G, V, residual[i, ], i, simulate)
      output[i, ] <- base[i, ] + update$shift
      variance[i, ] <- update$variance
    }
  }
  if (decompose) return(parts)
  list(mean = output, variance = variance)
}

# Model and estimand in `.reconstruct_selection()`.
.fitted_selection <- function(a, adjusted, simulate = FALSE, decompose = FALSE) {
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  y <- matrix(a$y, nrow(a$draws), length(a$y), byrow = TRUE)
  .reconstruct_selection(a, frame, y, adjusted, simulate = simulate, decompose = decompose)
}

# Draw or average the fitted cluster component before generating a new
# estimate within that cluster. A retained estimate belongs to the old row.
# Model and estimand in `.reconstruct_selection()`.
.selection_cluster <- function(a, adjusted, simulate = FALSE) {
  if (!a$multilevel || !is.null(a$mv)) .invalid("Cluster depth requires an explicit cluster model.")
  mu <- .location(a)
  frame <- .selection_frame(a, a$draws, mu, .tau_draws(a))
  center <- if (adjusted) mu else .observed_location(a, mu)
  variance <- matrix(0, nrow(mu), ncol(mu))
  retained <- frame$retained_blocks$cluster
  if (!is.null(retained)) return(list(mean = center + retained, variance = variance))
  for (i in seq_len(nrow(center))) {
    C <- frame$G_blocks$cluster[[i]]
    if (!any(C != 0)) next
    other <- frame$G_blocks$estimate[[i]]
    N <- if (is.null(other)) frame$V else frame$V + other
    r <- a$y - frame$location[i, ]
    if (!any(N != 0)) {
      center[i, ] <- center[i, ] + r
      next
    }
    update <- .gaussian_update(C, N, r, i, simulate)
    center[i, ] <- center[i, ] + update$shift
    variance[i, ] <- update$variance
  }
  list(mean = center, variance = variance)
}

# Model and estimand in `.selection_predict()`.
.selection_replication <- function(a, depth, response) {
  fitted <- depth == "estimate"
  mu <- if (fitted) .true_draws(a, FALSE) else .selection_cluster(a, FALSE, TRUE)$mean
  if (fitted && !response) return(mu)
  n <- nrow(mu)
  k <- ncol(mu)
  V <- .sampling_cov(a)
  G <- rep(list(matrix(0, k, k)), n)
  if (!fitted) {
    within <- .within(a, a$draws, .tau_draws(a))
    if (a$selection$roles[["estimate"]] == "condition") {
      mu <- mu + within * stats::rnorm(length(mu))
    } else G <- lapply(seq_len(n), function(i) diag(within[i, ]^2, k))
  }
  noise <- NULL
  if (a$selection$sampling) {
    noise <- .gaussian_rows(n, V)
    # After conditioning on both the truth and the fresh sampling error
    # every response is fixed, so the positive selection factor cancels.
    if (fitted || a$selection$roles[["estimate"]] == "condition") {
      return(if (response) mu + noise else mu)
    }
    V[] <- 0
  }
  center <- if (is.null(noise)) mu else mu + noise
  y <- .selected_joint_rng(a, center, lapply(G, function(g) g + V), a$draws)
  if (response) return(y)
  frame <- list(location = center, G = G, V = V, mean = mu, sampled_error = noise)
  .reconstruct_selection(a, frame, y, adjusted = FALSE, simulate = TRUE)$mean
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint selected prediction
#'
#' Generates a new publication event for unadjusted latent and response prediction.
#'
#' @section Model and estimand of published replications:
#' Conditional on retained context \eqn{H}, let \eqn{P_H=N(c,G+V)} be the
#' preselection response law. The published law is
#' \deqn{dP_H^*(y)=\frac{W(y)\,dP_H(y)}{\int W(v)\,dP_H(v)}.}
#' Here \eqn{W} multiplies eligible row weights or the weights of the best
#' eligible results within declared publication groups.
#'
#' @section Derivation:
#' 1. Rebuild kernels and publication groups at the prediction design.
#'    Generate conditioned sources jointly before weighting. Integrated
#'    dependencies must respect best-result groups.
#' 2. Marginal prediction uses fresh sources. At estimate depth draw
#'    fitted truth and hold it fixed for replication. Cluster depth retains
#'    only the fitted cluster, with a new within-cluster source. New rows of
#'    fitted groups hold the draws of `.linked_effects()` fixed in the same way.
#' 3. Add a conditioned sampling error to `center` or include `V` in
#'    the covariance. Pass this law to `.selected_joint_rng()`. If all
#'    sources are fixed the positive weight cancels. Return the response
#'    or reconstruct latent terms using `.reconstruct_selection()`.
#'
#' @section What must not change:
#' Publication groups and covariance blocks have different roles. Conditioned
#' sources can link groups. Do not copy fitted sampling errors into replications.
#'
#' @section Decisions:
#' * `2026-12-31-groups-in-new-data`
#'
#' @section Checks:
#' * `tests/testthat/test-selection-predictions.R`
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param context Target rows and sampling law.
#' @param mu,tau Fixed locations and scales.
#' @param depth Conditioning depth.
#' @param response Return responses.
#' @return Draw by prediction matrix.
#' @noRd
.selection_predict <- function(a, context, mu, tau, depth, response) {
  if (depth != "marginal") return(.selection_replication(a, depth, response))
  geometry <- NULL
  if (!context$fresh && length(a$mv$blocks)) {
    geometry <- .linked_geometry(a, context$data, context$new_groups)
    mu <- mu + .linked_effects(a, geometry, tau)
    geometry <- geometry$fresh
  } else if (!context$fresh && a$multilevel) {
    cluster <- .matched_clusters(a, context$data, context$new_groups, context$quiet)
    geometry <- list(cluster = cluster, linked = cluster <= max(a$cluster))
    effect <- cbind(.fitted_cluster_effects(a), 0)[, pmin(cluster, max(a$cluster) + 1L), drop = FALSE]
    mu <- mu + sqrt(.between_share(a, a$draws)) * tau * effect
  }
  target <- .selection_for_prediction(a, context, geometry)
  frame <- .selection_frame(target, a$draws, mu, tau, observed = FALSE)
  y <- .selected_joint_rng(target, frame$location, frame$cov, a$draws)
  if (response) return(y)
  .reconstruct_selection(target, frame, y, adjusted = FALSE, simulate = TRUE)$mean
}

# Model and estimand in `predict.brma()`.
.prediction_draws <- function(a, context, mu, tau, depth, response, adjusted, as_measure) {
  if (context$joint) return(.selection_predict(a, context, mu, tau, depth, response))
  data <- context$data
  S <- nrow(mu)
  K <- ncol(mu)
  if (depth == "estimate") {
    value <- .true_draws(a, adjusted)
    if (context$selected && response) {
      return(.selected_prediction(a, value, 0 * tau, TRUE, context))
    }
  } else if (depth == "cluster" && !is.null(a$selection)) {
    value <- .selection_cluster(a, adjusted, TRUE)$mean + .within(a, a$draws, tau) * stats::rnorm(S * K)
  } else if (isTRUE(data)) {
    value <- mu + .pooled_scale(a) * stats::rnorm(S)
  } else if (length(a$mv$blocks) && !context$selected) {
    geometry <- if (!context$fresh) .linked_geometry(a, data, context$new_groups)
    fresh <- if (is.null(geometry)) .prediction_geometry(a, data) else geometry$fresh
    value <- mu + .prediction_random(a, fresh, tau)
    if (!is.null(geometry)) value <- value + .linked_effects(a, geometry, tau)
  } else {
    center <- mu
    if (a$multilevel) {
      group <- if (context$fresh) .prediction_cluster(a, data) else .matched_clusters(a, data, context$new_groups, context$quiet)
      effect <- if (depth == "cluster") {
        a$draws[, .auxiliary_names(a, "gamma"), drop = FALSE]
      } else matrix(stats::rnorm(S * max(group)), S)
      if (!context$fresh) {
        linked <- unique(group[group <= max(a$cluster)])
        if (length(linked)) effect[, linked] <- .fitted_cluster_effects(a)[, linked]
      }
      center <- center + sqrt(.between_share(a, a$draws)) * tau * effect[, group, drop = FALSE]
      tau <- .within(a, a$draws, tau)
    }
    if (context$selected) return(.selected_prediction(a, center, tau, response, context))
    value <- center + tau * stats::rnorm(S * K)
  }
  if (!response) return(value)
  if (a$family != "normal") return(.count_response(a, value, depth, as_measure, data))
  value + .gaussian_rows(S, context$V)
}

# Model and estimand in `predict.brma()`.
.prediction_target <- function(a, context, type, depth, V_new) {
  has_blocks <- length(a$mv$blocks) > 0L
  list(type = type, conditioning_depth = depth, known_v = !is.null(a$V),
       random_formula = has_blocks, v_new = !is.null(V_new), new_rows = is.data.frame(context$data),
       mean_target = if (is.data.frame(context$data) && depth != "marginal") "labelled_group_effects" else
         switch(depth, marginal = "fixed_location", cluster = "cluster_location", estimate = "fitted_latent_effect"),
       covariance_target = if (type == "response") {
         if (a$family != "normal") a$family else if (!is.null(V_new)) "V_new" else
           if (!is.null(a$V)) "V" else "sampling_variance"
       } else if (type == "estimate" || type == "location" && depth == "estimate") "latent" else "none")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prediction by design and conditioning depth
#'
#' Constructs location, scale, latent and response samples for `predict()`.
#'
#' @section Model and estimand of posterior prediction:
#' For each posterior draw let \eqn{\theta=X\beta+b+u} with centered
#' Gaussian random contribution \eqn{u} and optional signed PET or PEESE
#' offset \eqn{b}. Gaussian observations add \eqn{e\sim N(0,V)} independently
#' before selection. `terms` gives the fixed location. For random formulas
#' `terms.scale` gives component SDs and `scale` the square root of the
#' summed variances. `estimate` draws \eqn{\theta}. A `response` gives a
#' Gaussian observation or the corrected effect estimator from
#' `.count_response()`, with paired counts for `as_measure = FALSE`.
#'
#' @section Derivation:
#' 1. Evaluate `BayesTools::bt_formula_at()` on the fit and target design.
#'    Unadjusted prediction includes applicable offsets using the target SE.
#'    `location` gives the fixed part, fitted cluster draws or fitted
#'    effects of `.effect_draws()` by depth.
#' 2. The depth decides first. Marginal depth, the default, draws new
#'    random effects for all rows, shared by equal labels, with and without
#'    `newdata`. Cluster depth can keep the cluster effects and estimate depth
#'    all effects of a random formula. Declared depth is the deepest one with
#'    labels, from `.declared_depth()`. In `newdata` the labels then decide: a
#'    fitted group keeps its effect, drawn by `.linked_effects()` or from the
#'    fitted clusters. `NA` or a missing grouping column gives an independent
#'    new group per row and a label in `new_groups` one new group for its rows.
#'    For a cluster model the contribution is
#'    \deqn{u_i=\tau_i[\sqrt{\rho}\gamma_{g_i}+\sqrt{1-\rho}\epsilon_i],}
#'    with independent standard normals. Cluster depth keeps the fitted
#'    \eqn{\gamma} and draws a new \eqn{\epsilon}. Estimate depth uses `.true_draws()`.
#'    For random formulas draw jointly with `.prediction_random()`.
#' 3. With `newdata = TRUE` average locations and use pooled components
#'    or the projected total from `.pooled_scale()`. A fresh cluster location
#'    uses \eqn{\sqrt{\rho}} times that SD. Responses and unadjusted selected
#'    estimates require individual rows.
#' 4. Gaussian replication adds fresh error with covariance `V` or `V_new`.
#'    Unadjusted selection uses `.selection_predict()` or `.selected_prediction()`.
#'    Transform each effect. With `conditional = TRUE`, `.estimate_rows()`
#'    filters joint draws by location inclusion, heterogeneity for total SD
#'    or component events for separate SDs.
#'
#' @section What must not change:
#' Design identity, conditioning depth and model inclusion are separate. The
#' fitted rows as `newdata` have the law of `newdata = NULL` at every depth.
#' Preserve full sampling dependence and original response variance.
#'
#' @section Decisions:
#' 2026-12-31-groups-in-new-data, 2026-12-31-conditioning-depth-before-labels
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-groups.R`
#' * `tests/testthat/test-prediction-parity.R`
#' * `tests/testthat/test-selection-predictions.R`
#'
#' @param object Fitted analysis.
#' @param newdata Fitted, explicit or pooled rows.
#' @param type Target quantity.
#' @param as_measure Convert counts to effects.
#' @param output_measure,transform Output map.
#' @param probs Summary probabilities.
#' @param bias_adjusted Remove bias mechanism.
#' @param quiet Suppress messages.
#' @param conditional Restrict to inclusion.
#' @param V_new New sampling covariance.
#' @param conditioning_depth Retained fitted sources.
#' @param new_groups Labels of new groups shared by rows.
#' @param R Known covariance of the fitted and the new groups.
#' @param ... Extra arguments.
#' @return Posterior samples or component samples.
#' @noRd
predict.brma <- function(object, newdata = NULL, type = "terms", as_measure = TRUE,
                         output_measure = NULL, transform = NULL, probs = c(.025, .5, .975),
                         bias_adjusted = TRUE, quiet = FALSE, conditional = FALSE, V_new = NULL,
                         conditioning_depth = "marginal", new_groups = NULL, R, ...) {
  specified <- !missing(conditioning_depth)
  a <- .analysis(object)
  if (...length()) {
    warning(warningCondition("Additional prediction arguments are ignored.",
                             class = "RoBMA_unused_argument", call = NULL))
  }
  .flag(as_measure, "as_measure")
  .flag(bias_adjusted, "bias_adjusted")
  .flag(quiet, "quiet")
  .flag(conditional, "conditional")
  .sample_probs(probs)
  if (!is.character(type) || length(type) != 1L || is.na(type)) .invalid("Supply a prediction type.")
  choices <- c("terms", "terms.scale", "scale", "marginal", "estimate", "effect", "response",
               "outcome", "location", "blup", "cluster", "true")
  type <- choices[pmatch(type, choices)]
  if (is.na(type)) .invalid("Select a unique prediction type.")
  newdata <- .prediction_data(newdata)
  requested <- .postfit_choice(conditioning_depth, c("marginal", "cluster", "estimate", "declared"), "conditioning_depth")
  conditioning_depth <- if (requested == "declared") .declared_depth(a) else requested
  components <- type == "terms.scale" && (length(a$mv$blocks) > 0L || (isTRUE(newdata) && !is.null(a$V)))
  pooled_cluster <- type == "cluster" && isTRUE(newdata)
  if (type %in% c("blup", "cluster", "true")) {
    depth <- if (type != "cluster") "estimate" else if (pooled_cluster) "marginal" else "cluster"
    if (specified && requested != depth) {
      .invalid(sprintf("type = '%s' fixes conditioning_depth = '%s'.", type, depth))
    }
    conditioning_depth <- depth
  }
  type <- switch(type, marginal = "terms", effect = "estimate", outcome = "response",
                 terms.scale = "scale", blup = "location", cluster = "location", true = "estimate", type)
  if (type %in% c("terms", "scale") && requested != "marginal") {
    .invalid("Terms are marginal predictors. Select a location or estimate for fitted effects.")
  }
  transformed <- !is.null(output_measure) || .normalize_effect_transform(transform) != "IDENTITY"
  if (type == "scale" && transformed) .invalid("Scale predictions are standard deviations.")
  if (type == "response" && !as_measure && transformed) {
    .invalid("Raw responses require an untransformed scale.")
  }
  # Only a paired-arm response has a separate raw-count representation.
  as_measure <- as_measure || a$family == "normal" || type != "response"
  if ((conditioning_depth == "cluster" || pooled_cluster) && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster depth requires a model fitted with cluster.")
  }
  # The depth decides which effects can stay fitted, then the labels in `newdata` decide which rows have them.
  linked <- conditioning_depth != "marginal" && !is.null(newdata)
  if (linked) .check_linked(a, newdata, type, conditioning_depth)
  if (!is.null(new_groups)) {
    if (!is.data.frame(newdata)) .invalid("'new_groups' needs a data frame 'newdata'.")
    if (!is.atomic(new_groups) || !is.null(dim(new_groups)) || anyNA(new_groups)) {
      .invalid("'new_groups' is a vector of labels. Use NA in 'newdata' for a new group per row.")
    }
    if (!a$multilevel && !length(a$mv$blocks)) .invalid("The model has no grouping variable for 'new_groups'.")
  }
  related <- !missing(R) && !is.null(R)
  if (related) {
    if (!is.data.frame(newdata)) .invalid("'R' needs a data frame 'newdata'.")
    a <- .extend_groups(a, R)
  }
  context <- .prediction_context(a, newdata, type, bias_adjusted, V_new, new_groups, fresh = !linked, quiet = quiet)
  newdata <- context$data
  if (!linked && !quiet && is.data.frame(newdata)) {
    if (type %in% c("estimate", "response") && .names_fitted_groups(a, newdata)) {
      .warn_marginal(paste("Fitted groups in 'newdata' get new effects with conditioning_depth = \"marginal\".",
                           "Use \"declared\" to keep their fitted effects."))
    } else if (type %in% c("estimate", "response") && related) {
      .warn_marginal(paste("New groups do not depend on the fitted effects of their relatives in 'R' with conditioning_depth = \"marginal\".",
                           "Use \"declared\" to predict them from their relatives."))
    } else if (!is.null(new_groups)) .warn_marginal("'new_groups' is not used with conditioning_depth = \"marginal\".")
  }
  keep <- .estimate_rows(a, conditional, if (type == "scale") "tau" else "intercept")
  if (!quiet && conditional) message("Conditional predictions are returned as one chain.")
  if (!quiet && isTRUE(newdata) && (a$has_mods || !is.null(a$scale))) {
    message("Averaging predictions over the fitted design.")
  }
  if (type == "scale") {
    if (components) {
      if (isTRUE(newdata)) return(pooled_heterogeneity(object, probs = probs, conditional = conditional))
      return(.scale_predictions(a, newdata, probs, conditional))
    }
    value <- if (is.null(newdata)) .row_scale(a) else if (isTRUE(newdata)) .pooled_scale(a) else
      .new_random_scale(a, newdata, .tau_draws(a, newdata))
  } else {
    mu <- if (isTRUE(newdata)) .location(a) else BayesTools::bt_formula_at(a$fit, newdata)
    if (context$shift && !context$joint) mu <- .bias_shift(context, a$draws, mu)
    if (isTRUE(newdata)) mu <- matrix(rowMeans(mu), ncol = 1L)
    colnames(mu) <- NULL
    if (pooled_cluster) {
      value <- mu + sqrt(.between_share(a, a$draws)) * .pooled_scale(a) * stats::rnorm(nrow(mu))
    } else if (type == "location" && conditioning_depth == "cluster") {
      # Draws of the cluster locations.
      center <- .location(a)
      value <- if (!is.null(a$selection)) .selection_cluster(a, bias_adjusted, TRUE)$mean else
        .cluster_location(a, a$draws, if (bias_adjusted) center else .observed_location(a, center), .tau_draws(a))
    } else if (type == "location" && conditioning_depth != "marginal") {
      value <- .effect_draws(a, bias_adjusted)$total
    } else if (type %in% c("terms", "location")) value <- mu
    else {
      # Only fitted rows have a depth here. New rows take their fitted effects from `context`.
      value <- .prediction_draws(a, context, mu, .prediction_scales(a, newdata), if (linked) "marginal" else conditioning_depth,
                                 type == "response", bias_adjusted, as_measure)
    }
    if (as_measure) value <- .effect_transform(value, a$measure, output_measure, transform)
  }
  if (any(!is.finite(value))) .unsupported("Nonfinite predictive samples")
  target <- .prediction_target(a, context, type, conditioning_depth, V_new)
  output <- .prediction(a, value, keep, probs, target, isTRUE(newdata),
                        pooled_cluster || conditioning_depth == "cluster",
                        conditional, as_measure, output_measure, transform)
  attr(output, "RoBMA_target") <- target
  if (!is.null(a$V)) attr(output, "brma_mv_prediction_target") <- target
  if (type == "response" && a$family == "normal") attr(output, "data") <- list(outcome = list(sei = context$se))
  output
}

# Ordered increments are derived. Export each fitted total and the
# declared shares, including draws in which an inclusion gate was closed.
.ordered_layout <- function(design, units, term) {
  slices <- Filter(function(unit) unit$term == term, units)
  suffix <- slices[[1L]]$label
  if (is.null(suffix)) suffix <- sub("^scale:", "", term)
  prefix <- paste0(BayesTools::bt_term_id(suffix, design$prefix), "_ordered_")
  # Terms can share the coordinates of their allocation.
  entry <- function(name, key) list(name = name, key = key, gate = FALSE, term = term)
  totals <- allocations <- list()
  for (j in seq_along(slices)) {
    unit <- slices[[j]]
    index <- if (length(slices) > 1L) paste0("[", j, "]") else ""
    totals[[j]] <- entry(paste0(prefix, "total", index), unit$total)
    for (own in unit$factors) {
      if (is.null(own$shares)) next
      # Slices share the allocation of a factor with an ID.
      if (own$shared && j > 1L) next
      levels <- design$levels[[own$axis]]
      levels <- levels[length(levels) - length(own$shares) + seq_along(own$shares)]
      name <- paste0(prefix, "allocation", if (length(unit$factors) > 1L) paste0("_", own$axis), if (!own$shared) index)
      allocations <- c(allocations, Map(entry, paste0(name, "[", levels, "]"), own$shares))
    }
  }
  c(totals, allocations)
}

.draw_layout <- function(spec, model) {
  layout <- list()
  keys <- unname(model$groups)
  ids <- names(model$groups)
  units <- Filter(function(unit) unit$law$distribution == "ordered", model$structured$units)
  ordered <- unique(vapply(units, function(unit) unit$term, ""))
  roots <- spec$component_scale$roots
  root_ids <- vapply(roots, function(root) root$id, "")
  for (j in seq_along(ids)) {
    label <- ids[j]
    if (j == length(spec$design$ids) + 1L && length(spec$random_monitors)) {
      for (id in names(spec$random_monitors)) {
        layout[[length(layout) + 1L]] <- list(name = id, key = id, gate = FALSE, auxiliary = TRUE)
      }
    }
    if (label == "mu_intercept" && !spec$has_mods && !length(spec$mv$blocks)) label <- "mu"
    log_sd <- label == "tau" && !is.null(spec$scale)
    if (log_sd) label <- "log_tau_intercept"
    if (label %in% root_ids) {
      root <- roots[[match(label, root_ids)]]
      law <- model$priors[[label]]
      zero <- law$distribution == "point" && law$parameters$location == 0
      # Gated roots have an exact zero state. Keep them on the SD scale.
      log_sd <- root$targeted && !zero && !label %in% names(model$gates)
      if (log_sd) label <- root$design$ids[1L]
    }
    if (label == "tau" && length(spec$mv$switches)) label <- "tau_slab"
    if (label %in% names(spec$mv$gate_labels)) {
      for (key in .gate_label(spec$mv, label)) {
        layout[[length(layout) + 1L]] <- list(name = paste0("tau(", key, ")_indicator"),
                                              key = keys[j], gate = TRUE)
      }
      next
    }
    if ((keys[j] %in% names(model$gates) || keys[j] %in% .mixture_terms(list(model = model))) && !duplicated(keys)[j]) {
      name <- paste0(sub("\\[[0-9]+\\]$", "", label), "_indicator")
      layout[[length(layout) + 1L]] <- list(name = name, key = keys[j], gate = TRUE)
    }
    increment <- keys[j] %in% ordered
    if (increment && !duplicated(keys)[j]) {
      member <- units[[which(vapply(units, function(u) u$term == keys[j], logical(1L)))[1L]]]
      design <- if (length(member$component)) roots[[member$component]]$design else
        if (ids[j] %in% model$scale$ids) model$scale else model$design
      layout <- c(layout, .ordered_layout(design, units, keys[j]))
    }
    # For exchangeable factors only the invariant unit quantities
    # belong to the public view. Preserve primitives for auxiliary output.
    plan <- spec$mv$structure
    raw <- if (length(plan$units)) c("tau", names(plan$laws)) else setdiff(names(plan$laws), plan$cor_id)
    primitive <- ids[j] %in% c(raw, names(spec$mv$component_plan$laws)) || label == "tau_slab"
    layout[[length(layout) + 1L]] <- list(name = label, key = ids[j], gate = FALSE,
                                          auxiliary = increment || primitive, log_sd = log_sd)
  }
  for (id in setdiff(names(model$bindings), c(ids,names(spec$random_monitors)))) {
    layout[[length(layout) + 1L]] <- list(name = id, key = id, gate = FALSE,
                                          auxiliary = id %in% names(model$structured$monitor))
  }
  labels <- vapply(layout, function(row) row$name, "")
  if (anyDuplicated(labels)) {
    label <- labels[anyDuplicated(labels)]
    if (length(ordered)) stop(errorCondition(paste0("Ordered sampled parameter '", label,
      "' conflicts with existing fitted draws. Rename the conflicting predictor."),
      class = c("RoBMA_ordered_draws_conflict", "RoBMA_ordered_draws_unavailable", "RoBMA_input_error")))
    .invalid(paste("Rename the moderator that collides with", label))
  }
  # Public parameter order follows the declared terms, independent of how
  # the compiler groups stochastic and derived monitors.
  layout <- setNames(layout, labels)
  if ("log_tau_intercept" %in% labels) {
    at <- which(startsWith(labels, "log_tau_"))
    layout[at] <- layout[c("log_tau_intercept", setdiff(labels[at], "log_tau_intercept"))]
    names(layout)[at] <- c("log_tau_intercept", setdiff(labels[at], "log_tau_intercept"))
  }
  bias <- c(grep("^omega\\[", labels, value = TRUE), intersect(c("PET","PEESE"), labels))
  at <- which(labels %in% bias)
  layout[at] <- layout[bias]
  names(layout)[at] <- bias
  layout
}

# The fitted draws with the coefficients on the requested scale of the
# predictors. The SD of a scale formula is the one at its intercept, also
# returned as its logarithm. The sampled shares of ordered terms and auxiliary
# coordinates stay as fitted.
# Model and estimand in `.public_draws()`.
.scaled_draws <- function(a, standardized) {
  draws <- a$draws
  fallback <- character()
  logs <- list()
  if (standardized) return(list(draws = draws, logs = logs, fallback = fallback))
  intercept <- NULL
  replace <- function(values) {
    changed <- colnames(values)[!vapply(colnames(values), function(id) identical(values[, id], draws[, id]), NA)]
    draws[, colnames(values)] <<- values
    # The total of an ordered term is the sum of its increments.
    for (unit in a$fit$model$structured$units) {
      if (unit$law$distribution == "ordered" && any(unit$ids %in% changed)) {
        draws[, unit$total] <<- rowSums(draws[, unit$ids, drop = FALSE])
      }
    }
  }
  original <- if (!.report_standardized(a$design, FALSE)) {
    tryCatch(BayesTools::bt_basis_inputs(a$fit$model, a$draws), BayesTools_design_basis_unavailable = function(e) NULL)
  }
  if (is.null(original)) fallback <- "mods" else {
    # Centered predictors define an intercept that the formula leaves out.
    extra <- setdiff(colnames(original), a$design$ids)
    if (length(extra)) intercept <- original[, extra, drop = FALSE]
    replace(original[, a$design$ids, drop = FALSE])
  }
  scale <- function(design, root, label) {
    if (.report_standardized(design, FALSE)) {
      fallback <<- c(fallback, label)
      return(invisible(NULL))
    }
    slopes <- design$ids[-1L]
    coefficients <- cbind(0, a$draws[, slopes, drop = FALSE]) %*% t(bt_basis(design))
    colnames(coefficients) <- c(root, slopes)
    sd <- a$draws[, root]
    logs[[root]] <<- log(sd) + coefficients[, 1L]
    # The SDs and variances of formula random effects are not logarithms.
    if (length(a$mv$blocks) && any(2 * logs[[root]] > log(.Machine$double.xmax))) .intercept_sd_range()
    coefficients[, 1L] <- ifelse(sd == 0, 0, exp(logs[[root]]))
    replace(coefficients)
  }
  if (!is.null(a$scale)) scale(a$scale, "tau", "scale")
  for (root in a$component_scale$roots) {
    if (length(root$ids)) scale(root$design, root$id, .scale_root_label(a, root))
  }
  list(draws = draws, logs = logs, intercept = intercept, fallback = fallback)
}

# The event that defines each reported quantity of the conditional summary, by
# the coordinate of the draws. Other coordinates are not conditioned.
# Model and estimand in `.public_draws()`.
.draw_events <- function(a) {
  events <- list()
  groups <- a$fit$model$groups
  scale_ids <- c(a$scale$ids[-1L], unlist(lapply(a$component_scale$roots, function(root) c(root$id, root$ids)), use.names = FALSE))
  for (id in intersect(c(a$design$ids, scale_ids), names(groups))) events[[id]] <- a$events[, groups[[id]]]
  if (is.null(a$component_scale)) {
    simple <- length(a$mv$blocks) <= 1L && is.null(a$mv$structure)
    events$tau <- if (simple) a$events[, "tau"] else .heterogeneity_event(a)
  }
  if (is.null(a$mv) && !is.null(a$cluster)) events$rho <- .cluster_allocation_event(a)
  if (!is.null(a$bias)) {
    branch <- a$bias$kind[a$draws[, "bias_indicator"]]
    for (id in grep("^omega\\[", colnames(a$draws), value = TRUE)) events[[id]] <- branch == "selection"
    for (id in c("PET", "PEESE")) events[[id]] <- branch == id
  }
  events
}

# The events of the reported random effects: those of the table, and for a
# quantity that the table leaves out those of its plot and test. A variance has
# the event of its SD, and a multiplier, as in the table, that of its block.
# Model and estimand in `.public_draws()`.
.random_draw_events <- function(object, a, labels, standardized) {
  known <- list()
  for (block in .summary_blocks(object, a, standardized)) {
    if (isTRUE(block$variance) || block$section == "common") known[block$labels] <- list(block$event)
  }
  shared <- list()
  for (label in labels) {
    if (label %in% names(known)) next
    block <- .block_label(a, .plot_random_name(a, label))
    if (grepl("^tau2?_mult[(]", if (is.null(block)) label else block$field)) {
      known[[label]] <- if (is.null(block)) .heterogeneity_event(a) else
        if (is.null(a$component_scale)) .block_active(a, block$key) else a$events[, .scale_event(a, block$key)]
      next
    }
    sd <- sub("(^|: )tau2(?=$|[(]|_common$|_total$)", "\\1tau", label, perl = TRUE)
    if (sd %in% names(known)) {
      known[[label]] <- known[[sd]]
      next
    }
    # The SDs of the coefficients of one block have the same event.
    id <- .plot_random_name(a, sd)
    block <- .block_label(a, id)
    field <- if (is.null(block)) id else block$field
    group <- if (startsWith(field, "tau(") && (!is.null(block) || length(a$mv$blocks) == 1L)) paste0(block$key, ": tau") else id
    if (is.null(shared[[group]])) shared[[group]] <- .plot_values(object, a, id, standardized)$included[, 1L]
    known[[label]] <- shared[[group]]
  }
  known[labels]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reported joint posterior coordinates
#'
#' Aligns posterior exports with summary coefficients, random quantities and events.
#'
#' @section Model and estimand of reported posterior draws:
#' For joint draw \eqn{\theta_d} report \eqn{h_j(\theta_d)} in coordinate \eqn{j}
#' on its defining population \eqn{A_j}. Conditional exports mark the
#' complement of each \eqn{A_j} missing while preserving the joint row index.
#'
#' @section Derivation:
#' 1. For raw locations use `BayesTools::bt_basis_inputs()` with the model
#'    and draws. Keep any induced intercept and sum transformed increments
#'    to recover ordered totals. For log scales apply `BayesTools::bt_basis()`
#'    to the design and multiply its matrix by \eqn{(0,\alpha)^T}.
#'    Add the first element to \eqn{\log t} and exponentiate for an SD.
#' 2. Resolve inclusion by model group, bias branch or the random coordinate's
#'    summary event. Variances inherit SD events and multipliers their block
#'    event. Append reported random measures on those same rows.
#' 3. `given` masks excluded entries. Undefined correlations and log zero
#'    are missing. Preserve structural zeros on the SD scale.
#'
#' @section What must not change:
#' Do not independently compact columns. Leave model states and auxiliary
#' draws aligned. Basis fallback must remain visible.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-draws.R`
#' * `tests/testthat/test-summary.R`
#'
#' @param object Fitted analysis.
#' @param a Prepared analysis.
#' @param include_auxiliary Include sampler coordinates.
#' @param standardized Use fitted coordinates.
#' @param conditional Mask outside inclusion.
#' @return Joint draw matrix.
#' @noRd
.public_draws <- function(object, a, include_auxiliary = FALSE, standardized = FALSE, conditional = FALSE) {
  layout <- a$layout
  scaled <- .scaled_draws(a, standardized)
  events <- if (conditional) .draw_events(a)
  given <- function(x, event) {
    if (!is.null(event)) x[!event] <- NA_real_
    x
  }
  if (!include_auxiliary) {
    hidden <- vapply(layout, function(row) isTRUE(row$auxiliary), logical(1))
    layout <- layout[!hidden & !names(layout) %in% names(a$latent$laws)]
  }
  states <- if (any(vapply(layout, function(row) isTRUE(row$gate), NA))) .model_states(a)
  draws <- do.call(cbind, lapply(layout, function(row) {
    if (row$gate) {
      if (row$key %in% names(a$mv$gate_labels)) return(as.numeric(a$events[, row$key]))
      return(states[, row$key])
    }
    logs <- if (isTRUE(row$log_sd)) scaled$logs[[row$key]]
    x <- if (is.null(logs)) scaled$draws[, row$key] else logs
    if (conditional && !isTRUE(row$auxiliary)) {
      x <- given(x, if (is.null(row$term)) events[[row$key]] else a$events[, row$term])
    }
    defined <- .correlation_defined(a, row$key)
    if (!is.null(defined)) x[!defined] <- NA_real_
    if (include_auxiliary && !is.null(a$mv$components)) {
      for (j in seq_along(a$mv$components)) {
        id <- a$mv$components[[j]]$cor_id
        if (!is.null(id) && identical(row$key, a$mv$component_plan$ids[[j]][[id]])) {
          root <- if (is.null(a$component_scale)) "tau" else {
            a$component_scale$roots[[a$component_scale$block_root[j]]]$id
          }
          active <- .mv_shares(a, a$draws)[, j] > 0 & a$draws[, root] > 0
          x[!active] <- NA_real_
        }
      }
    }
    if (isTRUE(row$log_sd)) {
      if (is.null(logs)) x <- log(x)
      x[x == -Inf] <- NA_real_
    }
    x
  }))
  if (!is.null(scaled$intercept)) {
    draws <- cbind(given(scaled$intercept, if (conditional) .induced_intercept_event(a)), draws)
  }
  if (!is.null(a$budget)) {
    draws <- cbind(draws, if (conditional) .conditional_total_draws(a) else .total_draws(a))
  }
  if (length(a$mv$blocks)) {
    measures <- .public_random_draws(a, include_auxiliary, standardized)
    columns <- setdiff(colnames(measures), colnames(draws))
    measures <- measures[, columns, drop = FALSE]
    if (conditional) {
      events <- .random_draw_events(object, a, columns, standardized)
      for (id in columns) measures[, id] <- given(measures[, id], events[[id]])
    }
    draws <- cbind(draws, measures)
  }
  note <- .report_note(structure(list(), standardized = scaled$fallback))
  if (!is.null(note)) warning(warningCondition(note, class = "RoBMA_original_scale_unavailable", call = NULL))
  draws
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Two-arm response prediction
#'
#' Simulates arm counts or their effect estimators for `predict.brma()`.
#'
#' @section Model and estimand of count replications:
#' For effect \eqn{\theta} and shared midpoint \eqn{\eta} set
#' \eqn{\eta_1=\eta+\theta/2}, \eqn{\eta_2=\eta-\theta/2}.
#' Conditional arms are independent binomials with sizes \eqn{n_j} and
#' probabilities \eqn{\mathrm{logit}^{-1}(\eta_j)}, or Poissons with
#' means \eqn{n_j\exp(\eta_j)} for exposures \eqn{n_j}.
#'
#' @section Derivation:
#' 1. Use posterior `pi` or `phi` at estimate depth. Otherwise pass the
#'    midpoint prior and `S*K` to `BayesTools::bt_rng()`. Apply the logit
#'    to the binomial midpoint only. Simulate `x1` and `x2`.
#' 2. Return both counts or subtract the second arm statistic from the
#'    first. For binomial data use \eqn{\log[(x_j+c)/(n_j-x_j+c)]} with
#'    \eqn{c=1/2} if any cell is zero and zero otherwise. For Poisson data
#'    use \eqn{\log[(x_j+c)/n_j]} with \eqn{c=1/2} if either count is zero.
#'
#' @section What must not change:
#' Use the same midpoint and correction for both arms. New midpoint
#' draws make marginal and cluster predictions partly prior predictive.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param effect Latent contrasts.
#' @param depth Conditioning depth.
#' @param as_measure Return effect estimates.
#' @param newdata Target sizes or exposures.
#' @return Effect or alternating arm columns.
#' @noRd
.count_response <- function(a, effect, depth, as_measure, newdata) {
  bin <- a$family == "binomial"
  S <- nrow(effect)
  K <- ncol(effect)
  sizes <- .new_count_sizes(a, newdata)
  n1 <- matrix(sizes$n1, S, K, byrow = TRUE)
  n2 <- matrix(sizes$n2, S, K, byrow = TRUE)
  center <- if (depth == "estimate") {
    a$draws[,.auxiliary_names(a,if (bin) "pi" else "phi"),drop=FALSE]
  } else matrix(BayesTools::bt_rng(a$midpoint,S*K),S,K)
  if (bin) {
    eta <- stats::qlogis(center)
    x1 <- matrix(stats::rbinom(S*K, n1, stats::plogis(eta+effect/2)),S,K)
    x2 <- matrix(stats::rbinom(S*K, n2, stats::plogis(eta-effect/2)),S,K)
    if (as_measure) {
      adjust <- .5 * (x1==0 | x1==n1 | x2==0 | x2==n2)
      return(log((x1+adjust)/(n1-x1+adjust)) - log((x2+adjust)/(n2-x2+adjust)))
    }
  } else {
    rate1 <- exp(log(n1) + center + effect/2)
    rate2 <- exp(log(n2) + center - effect/2)
    if (any(!is.finite(rate1) | !is.finite(rate2) | rate1 == 0 | rate2 == 0)) {
      .unsupported("A Poisson response mean beyond numeric range")
    }
    x1 <- matrix(stats::rpois(S*K, rate1),S,K)
    x2 <- matrix(stats::rpois(S*K, rate2),S,K)
    if (as_measure) {
      adjust <- .5 * (x1==0 | x2==0)
      return((log(x1 + adjust) - log(n1)) - (log(x2 + adjust) - log(n2)))
    }
  }
  pair <- cbind(x1,x2)[,as.vector(rbind(seq_len(K),K+seq_len(K))),drop=FALSE]
  colnames(pair) <- paste0(rep(if (bin) c("ai","ci") else c("x1i","x2i"), K),
                           "[",rep(seq_len(K),each=2L),"]")
  pair
}

# Select a publication interval using its log probability. Within the
# chosen interval, interpolate on the smaller tail to avoid rounding a
# far-tail CDF to one before applying the inverse Normal CDF.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent publication intervals
#'
#' Samples unadjusted outcomes or latent effects for independent selection rows.
#'
#' @section Model and estimand of scalar selected prediction:
#' On the signed scale \eqn{Y=T+e}, \eqn{T\sim N(\mu,\tau^2)} and
#' \eqn{e\sim N(0,s^2)} independently. Publication multiplies the density
#' on interval \eqn{j} by \eqn{\omega_j}. Let \eqn{\sigma^2=\tau^2+s^2}.
#'
#' @section Derivation:
#' 1. Standardize signed effect boundaries to `lo` and `hi`. Each bin
#'    has unnormalized mass \eqn{a_j=\omega_j[\Phi(h_j)-\Phi(l_j)]}.
#'    The normalized density there is
#'    \deqn{f(y)=\frac{\omega_j\phi((y-\mu)/\sigma)}{\sigma\sum_k a_k}.}
#' 2. Draw the interval using cumulative `mass` after subtracting the
#'    maximum log mass and exponentiating. Invert a uniform CDF value
#'    between its endpoints. Reflect right tails by \eqn{\Phi(-x)=1-\Phi(x)}.
#' 3. At realized \eqn{y} the weight cancels. Draw truth with mean
#'    \eqn{\mu+k(y-\mu)} and variance \eqn{ks^2}, `gain` \eqn{k=\tau^2/\sigma^2}.
#'    Exempt rows use their ordinary marginal law. Undo the sign.
#'
#' @section What must not change:
#' Use sampling SEs for cutpoints and total SD for standardization.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-selection-predictions.R`
#' * `tests/testthat/test-prediction-parity.R`
#'
#' @param a Prepared analysis.
#' @param center,tau Conditional locations and latent SDs.
#' @param response Return observations.
#' @param context Bias settings and SEs.
#' @return Draw by prediction matrix.
#' @noRd
.selected_prediction <- function(a, center, tau, response, context) {
  b <- context$bias
  n <- nrow(center)
  bins <- length(b$cuts) - 1L
  weights <- a$draws[, sprintf("omega[%d]", seq_len(bins)), drop = FALSE]
  output <- center
  for (i in seq_len(ncol(center))) {
    se <- context$se[i]
    mu <- b$sign * center[, i]
    sd <- sqrt(tau[, i]^2 + se^2)
    if (b$exempt[i]) {
      y <- stats::rnorm(n, mu, if (response) sd else tau[, i])
    } else {
      breaks <- outer(mu, b$z * se, function(m, z) z - m) / sd
      hi <- breaks[, seq_len(bins), drop = FALSE]
      lo <- breaks[, 1L + seq_len(bins), drop = FALSE]
      mass <- matrix(.log_interval_mass(lo, hi), n, bins) + log(weights)
      maximum <- apply(mass, 1L, max)
      if (any(!is.finite(maximum))) .unsupported("A selection normalizer outside numeric range")
      cdf <- exp(mass - maximum)
      for (j in 2:bins) cdf[, j] <- cdf[, j] + cdf[, j - 1L]
      selected <- cbind(seq_len(n), 1L + rowSums(cdf <= cdf[, bins] * stats::runif(n)))
      if (any(selected[, 2L] > bins)) .invalid("Could not select an occupied interval.")
      lower <- lo[selected]
      upper <- hi[selected]
      right <- lower > 0
      left_log <- stats::pnorm(ifelse(right, -upper, lower), log.p = TRUE)
      right_log <- stats::pnorm(ifelse(right, -lower, upper), log.p = TRUE)
      u <- stats::runif(n)
      logq <- right_log + log(u + (1 - u) * exp(left_log - right_log))
      y <- mu + sd * ifelse(right, -1, 1) * stats::qnorm(logq, log.p = TRUE)
      if (!response) {
        gain <- (tau[, i] / sd)^2
        y <- stats::rnorm(n, mu + gain * (y - mu), sqrt(gain) * se)
      }
    }
    output[, i] <- b$sign * y
  }
  output
}
