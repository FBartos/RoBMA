# Compile a scalar selector from the same declared paths as the fitted
# covariance. A step refers to one member of a Dirichlet split. Never infer
# its sibling set, parent or inclusion event from posterior values.
# Separate allocations have one tree each. Their selectors carry the SD that
# is divided and the blocks of their tree.
# Model and estimand in .allocation_cases().
.allocation_axis <- function(a) {
  path <- a$mv$component_plan$paths
  separate <- Filter(function(root) isTRUE(root$allocated), a$component_scale$roots)
  if (!length(path) || !is.null(a$component_scale) && !length(separate)) return(NULL)
  if (length(separate)) path <- path[unlist(lapply(separate, `[[`, "blocks"), use.names = FALSE)]
  mv <- a$mv
  axes <- list()
  for (key in names(path)) {
    steps <- path[[key]]
    for (i in seq_along(steps)) {
      s <- steps[[i]]
      gate <- s$gate
      if (!length(mv$component_plan$gates) && key %in% names(mv$switches)) {
        # An automatic nested formula switches as a whole. A user-defined
        # allocation across independent blocks keeps a gate at each leaf.
        at <- if (steps[[1L]]$id == "top") 1L else length(steps)
        if (i == at) gate <- mv$switches[[key]]
      }
      entry <- axes[[s$id]]
      if (is.null(entry)) {
        entry <- list(id = s$id, name = s$name, prefix = steps[seq_len(i - 1L)],
                      multiplier = s$multiplier, alpha = numeric(), gates = character(),
                      labels = character(), redistribute = FALSE)
      }
      label <- s$label
      if (is.null(label)) label <- if (s$id == "top") mv$component_names[s$index] else key
      entry$labels[s$index] <- label
      entry$alpha[s$index] <- s$alpha
      entry$gates[s$index] <- if (is.null(gate)) "" else gate
      if (!is.null(gate) && identical(mv$component_plan$gates[[gate]]$action, "redistribute")) {
        entry$redistribute <- TRUE
      }
      axes[[s$id]] <- entry
    }
  }
  for (id in names(axes)) {
    if (is.null(axes[[id]]$name) && startsWith(id, "child") &&
        length(axes[[id]]$labels) > 1L && length(axes[[id]]$prefix) == 1L &&
        identical(axes[[id]]$prefix[[1L]]$id, "top") &&
        !is.null(mv$component_names)) {
      axes[[id]]$name <- mv$component_names[axes[[id]]$prefix[[1L]]$index]
    }
    k <- length(axes[[id]]$alpha)
    axes[[id]]$order <- seq_len(k)
    axes[[id]]$ids <- if (k > 1L) paste0(id, "share", seq_len(k - 1L)) else character()
  }

  # A split's total includes the shares allocated by its ancestors.
  # A split-qualified proportion is local to that split. Unqualified
  # block proportions instead refer to the full retained variance.
  selectors <- list()
  add <- function(name, path, total = NULL, proportion = FALSE, local = FALSE, global = FALSE) {
    selectors[[name]] <<- list(path = path, total = total, proportion = proportion,
                               local = local, global = global)
  }
  root <- names(axes)[1L]
  if (!length(separate)) {
    add("tau_total", list(), root, global = TRUE)
    add("tau2_total", list(), root, global = TRUE)
  }
  # A share of all random effects needs one SD that is divided among them. With
  # separate allocations it is the share of the allocation, and named by it.
  share <- function(label, steps) {
    owner <- if (length(separate)) paste0(axes[[steps[[1L]]$id]]$name, ": ")
    add(paste0(owner, "tau2_prop(", label, ")"), steps, proportion = TRUE, global = TRUE)
  }
  for (key in names(path)) {
    for (field in c("tau", "tau2")) add(paste0(field, "(", key, ")"), path[[key]])
    share(key, path[[key]])
  }
  for (entry in axes) {
    if (!is.null(entry$name)) {
      # The names of a separate allocation refer to the variance of its blocks.
      realized <- length(separate) > 0L && !length(entry$prefix)
      for (field in c("tau_total", "tau2_total")) {
        add(paste0(entry$name, ": ", field), entry$prefix, entry$id, global = realized)
      }
      for (j in seq_along(entry$labels)) {
        step <- list(id = entry$id, index = j)
        add(paste0(entry$name, ": tau2_prop(", entry$labels[j], ")"),
            c(entry$prefix, list(step)), proportion = TRUE, local = !realized, global = realized)
      }
    }
    # Expose an intermediate or named parent without confusing it with
    # a leaf that happens to have the same spelling.
    for (j in seq_along(entry$labels)) {
      label <- entry$labels[j]
      if (is.na(label) || label %in% names(path)) next
      step <- list(id = entry$id, index = j)
      full_path <- c(entry$prefix, list(step))
      child_ids <- names(axes)[vapply(axes, function(ax) {
        length(ax$prefix) == length(full_path) && all(vapply(seq_along(full_path), function(k) {
          identical(ax$prefix[[k]]$id, full_path[[k]]$id) && identical(ax$prefix[[k]]$index, full_path[[k]]$index)
        }, logical(1L)))
      }, logical(1L))]
      child_total <- if (length(child_ids) == 1L) child_ids[1L] else NULL
      for (field in c("tau", "tau2")) add(paste0(field, "(", label, ")"), full_path, total = child_total)
      if (!length(separate) || length(full_path) > 1L) share(label, full_path)
    }
  }
  top <- function(id) if (length(axes[[id]]$prefix)) axes[[id]]$prefix[[1L]]$id else id
  owner <- vapply(path, function(steps) steps[[1L]]$id, "")
  sd <- vapply(separate, function(root) root$id, "")
  names(sd) <- vapply(separate, function(root) owner[[root$blocks[1L]]], "")
  selectors <- lapply(selectors, function(x) {
    id <- if (length(x$path)) top(x$path[[1L]]$id) else top(x$total)
    c(x, list(root = id, keys = names(path)[owner == id], sd = if (length(separate)) sd[[id]] else "tau"))
  })
  list(path = path, axes = axes, root = root, selectors = selectors)
}

# Multiplying independent variance shares leaves one SD coordinate for
# replacement. All other shares retain their fitted values. Beyond two
# splits only full beta products (including unit uniforms) support point tests.
# Model and estimand in .allocation_cases().
.append_share <- function(state, share) {
  if (is.null(share) || state$fixed && state$shift == 0) return(state)
  if (is.null(state$split)) state$split <- share else if (is.null(state$secondary)) {
    state$secondary <- share
  } else state$additional <- c(state$additional, list(share))
  state$fixed <- FALSE
  state
}

.gate_display_name <- function(a, g) {
  for (root in a$component_scale$roots) if (identical(root$id, g)) return(.scale_root_label(a, root))
  if (identical(g, "tau")) return("tau")
  if (identical(g, "rho")) return("rho")
  lbl <- if (!is.null(a$mv)) .gate_label(a$mv, g) else g
  if (is.null(lbl) || is.na(lbl) || !nzchar(lbl)) g else as.character(lbl)
}

.join_names_and <- function(x) {
  n <- length(x)
  if (n == 0L) return("")
  if (n == 1L) return(x)
  if (n == 2L) return(paste(x, collapse = " and "))
  paste0(paste(x[-n], collapse = ", "), ", and ", x[n])
}

# Format the exact conditional inclusion event from the Boolean truth table of
# retained (include == TRUE) gate combinations over `gates`.
# Model and estimand in .allocation_cases().
.gate_condition_text <- function(a, gates, on_mat, tau_restricted = FALSE) {
  if (!length(gates) || !is.matrix(on_mat) || !nrow(on_mat)) {
    return(if (isTRUE(tau_restricted)) "positive tau" else NULL)
  }
  keys <- apply(on_mat, 1L, function(r) paste(as.integer(r), collapse = ""))
  on_mat <- on_mat[!duplicated(keys), , drop = FALSE]
  # Drop gates that are unconstrained across every retained combination of the remaining gates.
  keep <- rep(TRUE, ncol(on_mat))
  for (j in seq_len(ncol(on_mat))) {
    if (all(on_mat[, j]) || all(!on_mat[, j])) next
    other_cols <- which(keep & seq_len(ncol(on_mat)) != j)
    if (!length(other_cols)) {
      keep[j] <- FALSE
      next
    }
    t_keys <- apply(on_mat[on_mat[, j], other_cols, drop = FALSE], 1L,
                    function(r) paste(as.integer(r), collapse = ""))
    f_keys <- apply(on_mat[!on_mat[, j], other_cols, drop = FALSE], 1L,
                    function(r) paste(as.integer(r), collapse = ""))
    if (setequal(t_keys, f_keys)) keep[j] <- FALSE
  }
  gates <- gates[keep]
  on_mat <- on_mat[, keep, drop = FALSE]
  if (!length(gates)) return(if (isTRUE(tau_restricted)) "positive tau" else NULL)

  labels <- vapply(gates, function(g) .gate_display_name(a, g), character(1L), USE.NAMES = FALSE)
  always_on <- colSums(on_mat) == nrow(on_mat)
  always_off <- colSums(on_mat) == 0L
  req_lbls <- labels[always_on]
  off_lbls <- labels[always_off]
  rem_idx <- which(!always_on & !always_off)
  add_tau_qual <- function(txt) {
    if (!isTRUE(tau_restricted)) return(txt)
    if ("tau" %in% req_lbls) return(sub("\\btau\\b", "positive tau", txt))
    paste0(txt, " with positive tau")
  }

  parts <- character()
  if (length(req_lbls)) {
    if (length(req_lbls) == 1L && !length(rem_idx) && !length(off_lbls)) {
      return(add_tau_qual(paste0("inclusion of ", req_lbls)))
    }
    if (!length(rem_idx) && !length(off_lbls)) {
      return(add_tau_qual(paste0("joint inclusion of ", .join_names_and(req_lbls))))
    }
    parts <- c(parts, paste0("inclusion of ", .join_names_and(req_lbls)))
  }
  if (length(off_lbls)) {
    parts <- c(parts, paste0("exclusion of ", .join_names_and(off_lbls)))
  }
  if (length(rem_idx)) {
    rem_mat <- on_mat[, rem_idx, drop = FALSE]
    rem_keys <- apply(rem_mat, 1L, function(r) paste(as.integer(r), collapse = ""))
    rem_uniq <- rem_mat[!duplicated(rem_keys), , drop = FALSE]
    rem_lbls <- labels[rem_idx]
    is_any_one <- nrow(rem_uniq) == (2^length(rem_idx) - 1L) && all(rowSums(rem_uniq) >= 1L)
    if (is_any_one) {
      disj <- paste0("at least one of ", paste(rem_lbls, collapse = ", "))
      if (!length(parts)) return(add_tau_qual(paste0("inclusion of ", disj)))
      return(add_tau_qual(paste0(paste(parts, collapse = " and "), " with ", disj)))
    }
    if (length(parts)) {
      return(add_tau_qual(paste0(paste(parts, collapse = " and "), " and at least one competing component")))
    }
    return(add_tau_qual(paste0("inclusion of a valid subset of ", paste(rem_lbls, collapse = ", "))))
  }
  add_tau_qual(paste(parts, collapse = " and "))
}

# Local nested variance splits and unscaled subtotals owned by individual
# component-scale roots (independent of other roots and of within-root scale
# predictors, which cancel out of within-root shares).
# Model and estimand in .component_scale_local_target().
.component_scale_local_map <- function(a) {
  if (is.null(a$component_scale) || is.null(a$mv$component_plan$paths)) return(list())
  roots <- a$component_scale$roots
  keys <- names(a$mv$blocks)
  multi_root <- length(roots) > 1L
  out <- list()
  for (r_idx in seq_along(roots)) {
    root <- roots[[r_idx]]
    if (length(root$blocks) <= 1L || isTRUE(root$allocated)) next
    sub_keys <- root$blocks
    sub_idx <- match(sub_keys, keys)
    pub_lbl <- .scale_root_label(a, root)
    raw_lbl <- if (!is.null(root$label) && length(root$label) >= 1L && nzchar(as.character(root$label)[1L])) {
      as.character(root$label)[1L]
    } else pub_lbl
    axis_id <- paste0("scaleRoot", r_idx)
    k <- length(sub_keys)
    alpha <- vapply(sub_keys, function(bk) a$mv$component_plan$paths[[bk]][[1L]]$alpha, numeric(1L))
    axis <- list(id = axis_id, order = seq_len(k), alpha = alpha,
                 ids = if (k > 1L) paste0(axis_id, "share", seq_len(k - 1L)) else character())
    sub_labels <- if (multi_root) {
      .nested_leaf_labels(a$mv, sub_idx, pub_lbl, public = TRUE)
    } else {
      .component_labels(a$mv, sub_keys)
    }
    prefix <- if (multi_root) paste0(pub_lbl, ": ") else ""
    raw_prefix <- if (multi_root) paste0(raw_lbl, ": ") else ""
    for (j in seq_along(sub_keys)) {
      pub_share <- paste0(prefix, "tau2_prop(", sub_labels[j], ")")
      entry <- list(kind = "share", root_index = r_idx, root = root, pub_root = pub_lbl,
                    axis = axis, index = j, block_key = sub_keys[j],
                    public_label = pub_share)
      aliases <- unique(c(
        pub_share,
        paste0(prefix, "tau2_prop(", sub_keys[j], ")"),
        paste0(raw_prefix, "tau2_prop(", sub_labels[j], ")"),
        paste0(raw_prefix, "tau2_prop(", sub_keys[j], ")")
      ))
      for (al in aliases) if (!al %in% names(out)) out[[al]] <- entry
    }
    if (!length(root$ids) && multi_root) {
      for (fld in c("tau_total", "tau2_total")) {
        pub_tot <- paste0(prefix, fld)
        entry <- list(kind = fld, root_index = r_idx, root = root, pub_root = pub_lbl,
                      public_label = pub_tot)
        aliases <- unique(c(pub_tot, paste0(raw_prefix, fld)))
        for (al in aliases) if (!al %in% names(out)) out[[al]] <- entry
      }
    }
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Local shares of a shared component scale
#'
#' Selects a total or share for scalar tests and prior plots when several blocks use one scale root.
#'
#' @section Model and estimand of a component root share:
#' For a component scale \eqn{T} divided among blocks as
#' \eqn{V_j=T^2 W_j}, with independent Dirichlet vector \eqn{W}, the target
#' is \eqn{V_j/\sum_k V_k=W_j} given \eqn{T>0}. The total SD is \eqn{T}.
#'
#' @section Derivation:
#' 1. With inclusion probability `m_r` and positive probabilities under the
#'    alternative and null, the defining probability is
#'    \deqn{P(T>0)=m_r p_{\rm on}+(1-m_r)p_{\rm off}.}
#' 2. A positive probability leaves the independent beta margin from
#'    `.allocation_share()` unchanged. Restrict posterior rows by the actual
#'    positive-root event. Otherwise return no share cases.
#' 3. For totals use `.scale_target()` for this root and square for variance.
#'
#' @section What must not change:
#' Root inclusion and root positivity can differ. Never pool unrelated scales.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#'
#' @param a Prepared analysis.
#' @param label Component scale selector.
#' @param standardized Whether to retain fitted units.
#' @param component Requested model component.
#' @return A local scalar target or NULL for a different selector.
#' @noRd
.component_scale_local_target <- function(a, label, standardized, component = "auto") {
  loc <- .component_scale_local_map(a)
  if (!length(loc)) return(NULL)
  plain <- .label_strip_mu(label)
  entry <- loc[[plain]]
  if (is.null(entry)) {
    plain_sp <- sub("^([^():]+):([^ ])", "\\1: \\2", plain)
    entry <- loc[[plain_sp]]
  }
  if (is.null(entry)) return(NULL)
  if (!component %in% c("auto", "random")) .invalid("Use the random component for a variance allocation.")
  root <- entry$root
  rid <- root$id
  pub_root <- entry$pub_root
  m_r <- if (rid %in% names(a$model$inclusion)) a$model$inclusion[[rid]] else 1
  p_on <- .law_positive_prob(a$priors[[rid]])
  p_off <- .law_positive_prob(a$nulls[[rid]])

  if (identical(entry$kind, "share")) {
    sp <- .allocation_share(entry$axis, entry$index)
    rows <- .root_positive_event(a, rid)
    tot_pos <- m_r * p_on + (1 - m_r) * p_off
    cases <- if (tot_pos > 0) {
      br <- .scalar_case(sp$id, sp$law, rows, 1, include = TRUE)
      br$allocation <- sp
      list(br)
    } else list()
    on_zero <- m_r > 0 && p_on < 1
    off_zero <- (1 - m_r) > 0 && p_off < 1
    cond_text <- if (!on_zero && !off_zero) {
      NULL
    } else if (!on_zero && p_off == 0) {
      paste0("inclusion of ", pub_root)
    } else if (p_on == 0 && !off_zero) {
      paste0("exclusion of ", pub_root)
    } else {
      paste0("positive ", pub_root)
    }
    return(list(weights = setNames(1, entry$public_label), gate = entry$public_label,
                term = entry$public_label, component = "random", power = 1L,
                cases = cases, offset = 0, condition_text = cond_text))
  }

  target <- .scale_target(a, rid, standardized, list(logged = FALSE, root = root))
  target$weights <- setNames(1, entry$public_label)
  target$gate <- entry$public_label
  target$term <- entry$public_label
  target$component <- "random"
  target$power <- if (identical(entry$kind, "tau2_total")) 2L else 1L
  if (m_r < 1) {
    target$condition_text <- paste0("inclusion of ", pub_root)
  }
  target
}

# The products of the scale multipliers above the blocks of an allocation tree
# Model and estimand in .allocation_cases().
.path_multipliers <- function(tree, keys = names(tree$path)) {
  vapply(tree$path[keys], function(path) prod(vapply(path, function(step) step$multiplier, 0)), 0)
}

# Whether the total of the random effects is the SD that an allocation divides
# Model and estimand in .allocation_cases().
.total_is_root <- function(a) {
  tree <- .allocation_axis(a)
  is.null(tree) || all(.path_multipliers(tree) == 1)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' SDs and shares after allocation gates
#'
#' Builds the prior branches and posterior row sets used in scalar hypotheses and prior displays.
#'
#' @section Model and estimand of a retained variance allocation:
#' Let \eqn{T} be the SD of the selected root. At each split \eqn{s},
#' draw independent Dirichlet proportions \eqn{W_s}, with declared variance
#' factor \eqn{m_s} and active children \eqn{A_s} determined by the gates.
#' With `gate_action = "remove"` a child retains
#' \eqn{Q_{sj}=W_{sj}\mathbf{1}_{j\in A_s}}. Closed children lose their variance.
#' For a path to block \eqn{b} its scale variance is
#' \deqn{V_b=T^2\prod_{(s,j)\in b}m_s Q_{sj}.}
#' A realized total is the sum of retained variances in its tree, and its SD
#' is the square root. A global share divides a subtree sum by the retained
#' total. A local share divides by the retained sum at its named split.
#' Shares require a positive denominator.
#'
#' @section Derivation:
#' 1. `.allocation_axis()` binds `steps`, `terminal` and `sd` to the declared
#'    split and root. Products of variance factors give `dimensions`. A common
#'    factor cancels in a share. Different factors or gates below the split
#'    can invalidate a simple beta sum and are rejected here.
#' 2. Enumerate the relevant distinct gates once. For indicators \eqn{g_i},
#'    inclusion probabilities \eqn{\pi_i}, and root mixture weight \eqn{w_k},
#'    \deqn{p_{gk}=w_k\prod_i\pi_i^{g_i}(1-\pi_i)^{1-g_i}.}
#'    `sub_prob` is this prior mass. `sub_rows` matches both the gate pattern
#'    and sampled mixture choice. Select the alternative or null SD law accordingly.
#' 3. For an SD keep ancestor fractions. For a local share check the ancestors
#'    are active but cancel their common scale. Normalize over active siblings
#'    at the share denominator. `.allocation_share()` gives each beta ratio.
#'    At a terminal split include the
#'    sum of active weights. A closed path gives zero unless the denominator
#'    itself vanishes, in which case omit the share.
#' 4. For SDs use `slope` \eqn{\sqrt{\prod_s m_s}} and let `.append_share()`
#'    attach each square-root factor once. For shares start from one. Set
#'    `power` to two for variance or a product of proportions. A single share
#'    can instead use its beta law directly, preserving its boundary density.
#' 5. Conditional SDs require root and path inclusion and retain any spike
#'    inside the included prior. Conditional shares require positive root
#'    variance, an active target and a competing active fraction. Unconditional
#'    shares retain defined zeros and ones. `.scalar_prior()` normalizes the
#'    retained masses. Posterior tests restrict the same rows.
#'
#' @section What must not change:
#' An unrelated sibling gate cannot remove a local share. A separate allocation
#' has its own realized total. Do not equate the SD before switching with the retained SD.
#' The internal redistribution branch rescales surviving weights to sum to one,
#' but `.validate_random_ownership()` rejects that declaration.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#'
#' @param a Prepared analysis.
#' @param tree Declared axes and selectors.
#' @param selector Requested SD, variance or share.
#' @return Scalar target with weighted cases, reporting power and conditioning text.
#' @noRd
.allocation_cases <- function(a, tree, selector) {
  definition <- tree$selectors[[selector]]
  if (is.null(definition)) .invalid("Unknown variance allocation target.")
  axes <- tree$axes
  prop <- definition$proportion
  steps <- definition$path
  terminal <- definition$total
  root <- definition$root
  sd <- definition$sd
  # A sum of shares is beta distributed. Different scale paths and gates below
  # the quantity change its variance, or that of its split, by a random amount.
  blocks <- .selector_blocks(tree, definition)
  dimensions <- .path_multipliers(tree, if (prop) blocks$all else blocks$own)
  split <- if (definition$global) root else if (prop) steps[[length(steps)]]$id else terminal
  child_gate <- !is.null(split) && any(vapply(axes, function(axis) {
    split %in% vapply(axis$prefix, `[[`, "", "id") && any(nzchar(axis$gates))
  }, NA))
  if (length(unique(dimensions)) != 1L || child_gate) {
    .density_stop("The retained total mixes different scale paths or lower-level gates. Select a block SD or a local split.", kind = "method")
  }
  # Collect only gates that actually affect this target: ancestor sibling gates
  # outside a local split (or outside an SD under gate_action = 'remove') are excluded.
  gate_list <- character()
  for (j in seq_along(steps)) {
    step <- steps[[j]]
    axis <- axes[[step$id]]
    need_all <- axis$redistribute || (prop && (!definition$local || j == length(steps)))
    g_j <- if (need_all) axis$gates else axis$gates[step$index]
    gate_list <- c(gate_list, g_j)
  }
  if (!is.null(terminal)) {
    gate_list <- c(gate_list, axes[[terminal]]$gates)
  }
  gates <- unique(gate_list[nzchar(gate_list)])
  if (!is.null(a$nulls[[sd]])) gates <- c(gates, sd)
  if (length(gates) > 12L) .density_stop("More than 4096 allocation states require a smaller target.", kind = "method")
  inclusion <- a$model$inclusion[gates]
  zero <- prior("point", list(0))
  active_axis <- function(axis, enabled) !nzchar(axis$gates) | axis$gates %in% enabled
  included_on <- list()
  tau_restricted <- FALSE
  absent <- !isFALSE(a$averaged) && .heterogeneity_absent(a)
  cases <- unlist(lapply(seq_len(2^length(gates)), function(k) {
    on <- bitwAnd(k - 1L, bitwShiftL(1L, seq_along(gates) - 1L)) != 0L
    enabled <- gates[on]
    probability <- prod(ifelse(on, inclusion, 1 - inclusion))
    rows <- if (is.null(a$draws)) logical() else if (!length(gates)) rep(TRUE, nrow(a$draws)) else {
      rowSums(sweep(a$events[, gates, drop = FALSE], 2L, on, "!=")) == 0L
    }
    included <- !sd %in% gates || sd %in% enabled
    law <- if (included) a$priors[[sd]] else a$nulls[[sd]]
    sub_laws <- if (inherits(law, "bt_mixture")) law$laws else list(law)
    sub_probs <- if (inherits(law, "bt_mixture")) law$probability else 1
    law_has_zero <- inherits(law, "bt_mixture") && any(vapply(sub_laws, function(l) l$upper == 0, logical(1L)))
    choice_vec <- if (inherits(law, "bt_mixture") && !is.null(a$draws)) {
      .mixture_choice(a, sd, included)
    } else NULL
    Filter(Negate(is.null), lapply(seq_along(sub_laws), function(m) {
      sub_law <- sub_laws[[m]]
      sub_prob <- probability * sub_probs[m]
      sub_rows <- if (!is.null(choice_vec) && length(rows)) rows & (choice_vec == m) else rows
      if (prop && sub_law$upper == 0) return(NULL)
      value <- if (prop) prior("point", list(1)) else sub_law
      multiplier <- if (prop) 1 else dimensions[[1L]]
      shares <- list()
      positive <- TRUE
      for (j in seq_along(steps)) {
        step <- steps[[j]]
        axis <- axes[[step$id]]
        active <- active_axis(axis, enabled)
        if (!any(active) && prop) return(NULL)
        if (!active[step$index]) {
          if (prop && definition$local && j < length(steps)) return(NULL)
          positive <- FALSE
          break
        }
        if (prop && definition$local && j < length(steps)) next
        normalize <- axis$redistribute || (prop && (definition$local || step$id == root))
        subset <- if (normalize) which(active) else seq_along(active)
        if (length(subset) > 1L) {
          shares[[length(shares) + 1L]] <- .allocation_share(axis, step$index, subset)
        }
      }
      if (positive && !is.null(terminal)) {
        axis <- axes[[terminal]]
        active <- active_axis(axis, enabled)
        positive <- any(active)
        if (positive && !all(active) && !axis$redistribute) {
          shares[[length(shares) + 1L]] <- .allocation_share(axis, which(active))
        }
      }
      if (!positive) value <- zero
      # A variance proportion is conditionally included iff it is non-degenerate in
      # (0, 1) (target active and at least one competing component in the split active).
      # An SD conditions on its declared inclusion gates, retaining any zero mass
      # that belongs to the alternative prior itself (e.g., an explicit bt_mixture).
      condition <- if (prop) (positive && length(shares) > 0L) else (included && positive && !absent)
      if (condition && sub_prob > 0) {
        if (length(gates)) included_on[[length(included_on) + 1L]] <<- on
        if (prop && law_has_zero) tau_restricted <<- TRUE
      }
      state <- .scalar_case(sd, value, sub_rows, sub_prob, condition, slope = sqrt(unname(multiplier)))
      for (split in shares) state <- .append_share(state, split)
      .normalize_scalar_branch(state)
    }))
  }), recursive = FALSE)
  # A single proportion is directly beta-distributed, including its
  # correct one-sided density at either boundary.
  squared <- startsWith(.parse_parameter_ref(selector, blocks = .random_owners(a))$key, "tau2")
  if (prop && all(vapply(cases, function(s) is.null(s$secondary), logical(1)))) {
    squared <- FALSE
    cases <- lapply(cases, function(s) {
      if (s$fixed) return(s)
      part <- .scalar_case(s$split$id, s$split$law, s$rows, s$probability, s$include)
      part$allocation <- s$split
      part
    })
  }
  on_mat <- if (length(included_on)) do.call(rbind, included_on) else NULL
  cond_text <- .gate_condition_text(a, gates, on_mat, tau_restricted = tau_restricted)
  pub_gate <- .component_coordinate(a$mv, selector, public = TRUE)
  list(weights = setNames(1, selector), gate = pub_gate, term = selector, component = "random",
       power = if (squared) 2L else 1L, cases = cases, offset = 0, condition_text = cond_text)
}

# Model and estimand in .beta_product_interval_mass().
.gl_unit_rule <- function(n) {
  j <- seq_len(n - 1L)
  J <- matrix(0, n, n)
  J[cbind(j, j + 1L)] <- j / sqrt(4 * j^2 - 1)
  rule <- eigen(J + t(J), symmetric = TRUE)
  list(x = (rule$values + 1) / 2, w = rule$vectors[1L, ]^2)
}

# Model and estimand in .beta_product_probability().
.extract_beta_shapes <- function(splits) {
  ok <- vapply(splits, function(sp) {
    law <- sp$law
    law$lower == 0 && law$upper == 1 && (identical(law$distribution, "beta") || identical(law$distribution, "uniform"))
  }, logical(1))
  if (!all(ok)) return(NULL)
  alpha <- vapply(splits, function(sp) {
    if (identical(sp$law$distribution, "uniform")) return(1)
    if (isTRUE(sp$reverse)) sp$law$parameters$beta else sp$law$parameters$alpha
  }, 0)
  beta <- vapply(splits, function(sp) {
    if (identical(sp$law$distribution, "uniform")) return(1)
    if (isTRUE(sp$reverse)) sp$law$parameters$alpha else sp$law$parameters$beta
  }, 0)
  list(alpha = alpha, beta = beta)
}

# Model and estimand in .beta_product_probability().
.reduce_beta_shapes <- function(alpha, beta) {
  changed <- TRUE
  while (changed && length(alpha) > 1L) {
    changed <- FALSE
    n <- length(alpha)
    for (i in seq_len(n)) {
      for (j in seq_len(n)) {
        if (i == j) next
        if (abs(alpha[i] - (alpha[j] + beta[j])) <= 1e-12 * max(1, alpha[i])) {
          alpha[i] <- alpha[j]
          beta[i] <- beta[i] + beta[j]
          alpha <- alpha[-j]
          beta <- beta[-j]
          changed <- TRUE
          break
        }
      }
      if (changed) break
    }
  }
  list(alpha = alpha, beta = beta)
}

# Model and estimand in .beta_product_probability().
.is_iid_beta_one <- function(alpha, beta) {
  length(alpha) >= 2L &&
    all(abs(beta - 1) <= 1e-13) &&
    all(abs(alpha - alpha[1L]) <= 1e-12 * max(1, alpha[1L]))
}

# Model and estimand in .beta_product_interval_mass().
.beta_product_approx_u_knots <- function(alpha, beta) {
  if (min(alpha) < 1 || sum(beta) < 1) return(numeric(0))
  mu_s <- sum(digamma(alpha + beta) - digamma(alpha))
  var_s <- sum(trigamma(alpha) - trigamma(alpha + beta))
  if (!is.finite(mu_s) || !is.finite(var_s) || mu_s <= 0 || var_s <= 0) return(numeric(0))
  k_s <- mu_s^2 / var_s
  r_s <- mu_s / var_s
  q_u <- c(1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1 - 1e-4, 1 - 1e-6)
  s_q <- stats::qgamma(q_u, shape = k_s, rate = r_s)
  u_q <- exp(-s_q)
  sort(unique(u_q[is.finite(u_q) & u_q > 0 & u_q < 1]))
}

# Model and estimand in .beta_product_interval_mass().
.beta_product_interval_breaks <- function(alpha, beta, lo, hi) {
  u_k <- .beta_product_approx_u_knots(alpha, beta)
  # Geometric ladders away from u = 0 (when lo > 0) and u = 1 (when hi < 1)
  # keep adjacent panel ratios <= 4 so singular endpoints never span decades
  # on an unwarped panel.
  g_lo <- if (lo > 0 && hi > 4 * lo) {
    lim <- min(hi, 0.5)
    if (lim > 4 * lo) {
      k_max <- floor(log(lim / lo) / log(4))
      lo * 4^seq_len(k_max)
    } else numeric(0)
  } else numeric(0)
  g_hi <- if (hi < 1 && (1 - lo) > 4 * (1 - hi)) {
    lim_d <- min(1 - lo, 0.5)
    if (lim_d > 4 * (1 - hi)) {
      k_max <- floor(log(lim_d / (1 - hi)) / log(4))
      1 - (1 - hi) * 4^seq_len(k_max)
    } else numeric(0)
  } else numeric(0)
  tol_u <- 1e-12 * max(1, hi - lo)
  cand <- c(u_k, g_lo, g_hi)
  cand <- cand[is.finite(cand) & cand > lo + tol_u & cand < hi - tol_u]
  br <- sort(unique(c(lo, cand, hi)))
  if (length(br) == 2L) br <- c(lo, 0.5 * (lo + hi), hi)
  br
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Probability in an interval of a product of fractions
#'
#' Integrates the product law for `.beta_product_probability()`. The node helper represents the same law over its full support.
#'
#' @section Model and estimand of the mass of a product interval:
#' Let \eqn{U=\prod_i U_i} for independent \eqn{U_i\sim\operatorname{Beta}(a_i,b_i)}.
#' The required mass is \eqn{\int_l^h f_U(u)\,du}. Equivalently, for
#' \eqn{S=-\log U}, integrate \eqn{f_S} from \eqn{-\log h} to \eqn{-\log l}.
#'
#' @section Derivation:
#' 1. After `.reduce_beta_shapes()` use a beta CDF difference for one factor or
#'    a gamma CDF difference for identical \eqn{b_i=1,a_i=a} as derived in
#'    `.beta_product_probability()`. Otherwise pass the shapes and nodes to
#'    `BayesTools::bt_beta_product_log_pdf()`, with `log_scale` true for \eqn{S}.
#' 2. Differentiating \eqn{\log B(a_i+t,b_i)} at zero gives
#'    \deqn{\mu_S=\sum_i[\psi(a_i+b_i)-\psi(a_i)],\qquad v_S=\sum_i[\psi_1(a_i)-\psi_1(a_i+b_i)].}
#'    Gamma quantiles with shape \eqn{\mu_S^2/v_S} and rate
#'    \eqn{\mu_S/v_S} only place panel boundaries alongside geometric cuts.
#' 3. The orthonormal Legendre recurrence has off-diagonals
#'    \eqn{j/\sqrt{4j^2-1}} in `J` plus its transpose. Shift eigenvalues to
#'    \eqn{[0,1]} by \eqn{x=(1+\lambda)/2}. Halving the interval cancels
#'    the original weight factor two, leaving squared first eigenvector entries.
#' 4. On a panel of width \eqn{w}, measure distance from an endpoint by
#'    \eqn{w x^p}. Multiply each density by \eqn{wp\,x^{p-1}}. Use the log coordinate near one.
#'    The adaptive fallback integrates panels separately. `.beta_product_nodes()`
#'    uses both half intervals and normalizes after checking total mass, or
#'    transforms gamma quantiles directly for identical power laws.
#'
#' @section What must not change:
#' The gamma fit for knots must not replace the product density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m5.R`
#'
#' @param alpha,beta Shape vectors.
#' @param lo,hi Lower and upper product bounds.
#' @param n Quadrature order per panel.
#' @return Prior probability of the interval.
#' @noRd
.beta_product_interval_mass <- function(alpha, beta, lo, hi, n = 48L) {
  if (hi <= lo) return(0)
  red <- .reduce_beta_shapes(alpha, beta)
  alpha <- red$alpha
  beta <- red$beta
  if (length(alpha) == 1L) {
    return(stats::pbeta(hi, alpha[1L], beta[1L]) - stats::pbeta(lo, alpha[1L], beta[1L]))
  }
  if (.is_iid_beta_one(alpha, beta)) {
    d <- length(alpha)
    a <- alpha[1L]
    s_hi <- if (lo <= 0) Inf else -log(lo)
    s_lo <- if (hi >= 1) 0 else -log(hi)
    return(stats::pgamma(s_hi, shape = d, rate = a) - stats::pgamma(s_lo, shape = d, rate = a))
  }
  gl <- .gl_unit_rule(n)
  a_min <- min(alpha)
  a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
  b_sum <- sum(beta)
  eval_half <- function(a, b, warp_left, warp_right) {
    if (b <= a) return(0)
    if (warp_right && b == 1) {
      # Integrate the upper tail u in [a, 1] directly in s = -log(u) in [0, -log(a)]
      # so nodes near u = 1 never round to 1.0 even for arbitrarily small b_sum.
      s_hi <- -log(a)
      q <- min(64, max(1, 2 / b_sum))
      s <- s_hi * gl$x^q
      log_ds <- log(s_hi) + log(q) + (q - 1) * log(gl$x)
      lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, s, log_scale = TRUE)
      use <- is.finite(lp)
      if (!any(use)) return(0)
      return(sum(exp(lp[use] + log_ds[use]) * gl$w[use]))
    }
    span <- b - a
    if (warp_left) {
      p <- min(32, max(2, (a_mult + 1.5) / a_min))
      u <- a + span * gl$x^p
      log_du <- log(span) + log(p) + (p - 1) * log(gl$x)
    } else {
      u <- a + span * gl$x
      log_du <- rep(log(span), length(gl$x))
    }
    lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u)
    use <- is.finite(lp)
    if (!any(use)) return(0)
    sum(exp(lp[use] + log_du[use]) * gl$w[use])
  }
  br <- .beta_product_interval_breaks(alpha, beta, lo, hi)
  nb <- length(br) - 1L
  acc <- 0
  for (k in seq_len(nb)) {
    acc <- acc + eval_half(br[k], br[k + 1L], k == 1L && lo == 0, k == nb && hi == 1)
  }
  acc
}

# Model and estimand in .beta_product_interval_mass().
.beta_product_interval_mass_adaptive <- function(alpha, beta, lo, hi) {
  if (hi <= lo) return(0)
  a_min <- min(alpha)
  a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
  b_sum <- sum(beta)
  pw <- min(32, max(2, (a_mult + 1.5) / a_min))
  qw <- min(64, max(1, 2 / b_sum))
  eval_panel <- function(fn, a, b) {
    mid <- 0.5 * (a + b)
    v_whole <- stats::integrate(fn, a, b, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
    v_split <- stats::integrate(fn, a, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
      stats::integrate(fn, mid, b, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
    if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
    c(whole = unname(v_whole), split = unname(v_split))
  }
  br <- .beta_product_interval_breaks(alpha, beta, lo, hi)
  nb <- length(br) - 1L
  tot_split <- 0
  tot_err <- 0
  tryCatch({
    for (k in seq_len(nb)) {
      a_p <- br[k]; b_p <- br[k + 1L]
      if (b_p <= a_p) next
      if (k == nb && hi == 1 && b_p == 1) {
        s_hi <- -log(a_p)
        res <- eval_panel(function(x) {
          ss <- s_hi * x^qw
          lds <- log(s_hi) + log(qw) + (qw - 1) * log(x)
          lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, ss, log_scale = TRUE)
          ifelse(is.finite(lp), exp(lp + lds), 0)
        }, 0, 1)
      } else if (k == 1L && lo == 0) {
        sp_w <- b_p - a_p
        res <- eval_panel(function(x) {
          uu <- a_p + sp_w * x^pw
          ldu <- log(sp_w) + log(pw) + (pw - 1) * log(x)
          lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
          ifelse(is.finite(lp), exp(lp + ldu), 0)
        }, 0, 1)
      } else {
        res <- eval_panel(function(uu) {
          lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
          ifelse(is.finite(lp), exp(lp), 0)
        }, a_p, b_p)
      }
      tot_split <- tot_split + res[["split"]]
      tot_err <- tot_err + abs(res[["whole"]] - res[["split"]])
    }
    if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) return(NA_real_)
    unname(tot_split)
  }, error = function(e) NA_real_)
}

# Model and estimand in .beta_product_interval_mass().
.beta_product_nodes <- function(alpha, beta, n_half = 48L) {
  if (.is_iid_beta_one(alpha, beta)) {
    d <- length(alpha)
    a <- alpha[1L]
    gl <- .gl_unit_rule(2L * n_half)
    u <- exp(-stats::qgamma(1 - gl$x, shape = d, rate = a))
    return(list(x = u, mass = gl$w))
  }
  a_min <- min(alpha)
  a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
  b_sum <- sum(beta)
  p <- min(16, max(2, (a_mult + 1.5) / a_min))
  q <- min(16, max(1, 2 / b_sum))
  build <- function(nh) {
    gl <- .gl_unit_rule(nh)
    u_l <- 0.5 * gl$x^p
    log_du_l <- log(0.5 * p) + (p - 1) * log(gl$x)
    u_r <- 1 - 0.5 * gl$x^q
    log_du_r <- log(0.5 * q) + (q - 1) * log(gl$x)
    u <- c(u_l, u_r)
    log_du <- c(log_du_l, log_du_r)
    w <- c(gl$w, gl$w)
    lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u)
    mass <- ifelse(is.finite(lp), exp(lp + log_du) * w, 0)
    list(u = u, mass = mass, total = sum(mass))
  }
  res <- build(n_half)
  if (!is.finite(res$total) || res$total <= 0 || abs(res$total - 1) > 1e-4) {
    res <- build(max(128L, 2L * n_half))
  }
  if (!is.finite(res$total) || res$total <= 0 || abs(res$total - 1) > 1e-4) {
    .density_stop("The nested Beta product quadrature failed normalization checks.", kind = "method")
  }
  list(x = res$u, mass = res$mass / res$total)
}

# Exact 1D C++20 log-Beta convolution for arbitrary Beta/Uniform allocation depth
# (including single-split and reduced multi-split allocations).
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Prior probabilities of a nested SD
#'
#' Supplies strict tails and the continuous ordinate for `.scalar_probability()`.
#'
#' @section Model and estimand of the SD along an allocation path:
#' Within one gate and mixture state, let \eqn{T=b+aR\ge0} be the root SD
#' including fixed multipliers. Independent fractions \eqn{U_i} have beta
#' shapes \eqn{\alpha_i,\beta_i}. The SD is \eqn{Y=T\sqrt U} with
#' \eqn{U=\prod_i U_i}. The test needs \eqn{P(Y<x),P(Y>x)} and, when
#' requested, \eqn{f_Y(x)}. A zero root atom belongs to a separate case.
#'
#' @section Derivation:
#' 1. Reverse a beta fraction by swapping its shapes. Uniform fractions have
#'    both shapes one. For \eqn{X\sim\operatorname{Beta}(a,b)},
#'    \eqn{E[X^z]=B(a+z,b)/B(a,b)}. Multiplying by the moment for
#'    \eqn{\operatorname{Beta}(a+b,c)} cancels the shared gamma factors,
#'    giving \eqn{B(a+z,b+c)/B(a,b+c)}. Moments determine the law on
#'    \eqn{[0,1]}, so `.reduce_beta_shapes()` combines these two factors.
#' 2. If all reduced fractions are \eqn{\operatorname{Beta}(a,1)},
#'    \eqn{P(-\log U_i>s)=e^{-as}}. Thus \eqn{S=-\log U} is gamma
#'    with shape equal to the count and rate \eqn{a}. Its upper tail gives
#'    the lower product tail.
#' 3. For fixed \eqn{T=k>0} compare \eqn{U} with `u0` \eqn{=(x/k)^2}.
#'    Use beta or gamma tails when available and `.beta_product_interval_mass()`
#'    otherwise. The density is \eqn{2x f_U((x/k)^2)/k^2}, using
#'    `BayesTools::bt_beta_product_log_pdf()` at `u0` with the reduced shapes.
#'    At \eqn{x=k} put \eqn{B_*=\sum_i\beta_i}. By the endpoint expansion
#'    in `.beta_product_scale_upper_density()` the limit is infinite for
#'    \eqn{B_*<1}, zero for \eqn{B_*>1}, and otherwise
#'    \deqn{\frac{2}{k}\prod_i\frac{\Gamma(\alpha_i+\beta_i)}{\Gamma(\alpha_i)}.}
#' 4. For continuous \eqn{T} and a beta or gamma reduction, condition on
#'    \eqn{T}. Add `base_below` from `BayesTools::bt_law_probability()`
#'    with the root law, `at`, `slope` and `shift`. For \eqn{t>x} use
#'    \eqn{s=2\log(t/x)}, hence \eqn{dt=t\,ds/2}.
#'    \deqn{P(Y<x)=F_T(x)+\int_{s\ge0} F_U(e^{-s}) f_T(x e^{s/2})\frac{x e^{s/2}}{2}\,ds.}
#'    For `above` use only the integral with the complementary tail.
#' 5. For other products condition on \eqn{U} and average
#'    \eqn{F_T(x/\sqrt u)} and its upper tail against \eqn{f_U}.
#'    Below `u1` \eqn{=(x/t_{\max})^2} the whole mass goes below. Above
#'    `u2` \eqn{=(x/t_{\min})^2} it goes above, clipping both cuts to support.
#'    Use `.beta_product_scale_density()` for the density and the split
#'    limits at zero. Compare quadrature orders and check total mass before
#'    normalizing. Unrequested fields may be placeholders.
#'
#' @section What must not change:
#' Use each independent fraction once, preserve truncation and compute each tail directly.
#' A path with more than two full beta fractions still supplies a point
#' density. The general non-beta fallback at this depth supplies regions only.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/m5.wl`
#' * `tests/testthat/test-maths-m5.R`
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-milestone6-allocations.R`
#'
#' @param state Scalar case with root and split laws.
#' @param shapes Beta shapes in path order.
#' @param at Threshold on the SD scale.
#' @param need Requested probability, density or both.
#' @return Requested density and tails with zero atom mass for a continuous branch.
#' @noRd
.beta_product_probability <- function(state, shapes, at, need = "all") {
  parts <- Filter(Negate(is.null), c(list(state$split, state$secondary), state$additional))
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  fixed <- state$slope == 0
  if (at == 0) {
    d0 <- if (identical(need, "probability")) 0 else if (length(parts) == 1L) .split_zero_density(state, 1L) else .multi_split_zero_density(state, 1L)
    return(list(density = d0, below = 0, above = 1, atom = 0))
  }
  red <- .reduce_beta_shapes(shapes$alpha, shapes$beta)
  alpha <- red$alpha
  beta <- red$beta
  if (fixed) {
    k <- state$shift
    if (at > k) return(list(density = 0, below = 1, above = 0, atom = 0))
    if (at == k) {
      b_sum <- sum(beta)
      d_hi <- if (b_sum < 1 - 1e-12) Inf else if (b_sum > 1 + 1e-12) 0 else {
        exp(sum(lgamma(alpha + beta) - lgamma(alpha)) + log(2 / k))
      }
      return(list(density = d_hi, below = 1, above = 0, atom = 0))
    }
    u0 <- (at / k)^2
    om_u0 <- ((k - at) * (k + at)) / (k^2)
    dens <- if (identical(need, "probability")) 0 else {
      lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, u0)
      if (is.finite(lp)) exp(lp + log(2 * at) - 2 * log(k)) else 0
    }
    if (identical(need, "density")) {
      return(list(density = dens, below = 0, above = 0, atom = 0))
    }
    if (length(alpha) == 1L) {
      return(list(density = dens,
                  below = stats::pbeta(u0, alpha[1L], beta[1L], lower.tail = TRUE),
                  above = stats::pbeta(om_u0, beta[1L], alpha[1L], lower.tail = TRUE),
                  atom = 0))
    }
    if (.is_iid_beta_one(alpha, beta)) {
      d <- length(alpha)
      a <- alpha[1L]
      s0 <- -log(u0)
      return(list(density = dens,
                  below = stats::pgamma(s0, d, a, lower.tail = FALSE),
                  above = stats::pgamma(s0, d, a, lower.tail = TRUE),
                  atom = 0))
    }
    cdf_ok <- function(old, new, tol) {
      if (any(!is.finite(new))) return(FALSE)
      tot <- sum(new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      all(abs(new - old) <= tol * pmax(1e-290, abs(new)))
    }
    c_c <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 48L),
             above = .beta_product_interval_mass(alpha, beta, u0, 1, 48L))
    c_f <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 96L),
             above = .beta_product_interval_mass(alpha, beta, u0, 1, 96L))
    settled_fix <- cdf_ok(c_c, c_f, 1e-6)
    if (!settled_fix) {
      c_c <- c_f
      c_f <- c(below = .beta_product_interval_mass(alpha, beta, 0, u0, 192L),
               above = .beta_product_interval_mass(alpha, beta, u0, 1, 192L))
      settled_fix <- cdf_ok(c_c, c_f, 1e-5)
    }
    if (!settled_fix) {
      c_ad <- c(below = .beta_product_interval_mass_adaptive(alpha, beta, 0, u0),
                above = .beta_product_interval_mass_adaptive(alpha, beta, u0, 1))
      if (all(is.finite(c_ad)) && abs(sum(c_ad) - 1) <= 1e-4) {
        c_f <- c_ad
        settled_fix <- TRUE
      }
    }
    if (!settled_fix) {
      .density_stop("A nested prior probability is unstable across resolutions.", kind = "method")
    }
    norm <- sum(c_f)
    return(list(density = dens, below = unname(c_f["below"]) / norm,
                above = unname(c_f["above"]) / norm, atom = 0))
  }

  # Continuous (possibly shifted or negatively scaled) root T = shift + slope * R.
  t_ends <- sort(state$shift + state$slope * c(state$law$lower, state$law$upper))
  t_lo <- t_ends[1L]
  t_hi <- t_ends[2L]
  if (at > t_hi) return(list(density = 0, below = 1, above = 0, atom = 0))
  if (is.finite(t_hi) && at == t_hi) {
    d_hi <- if (identical(need, "probability")) 0 else {
      .beta_product_scale_upper_density(state$law, state$slope, state$shift, alpha, beta)
    }
    return(list(density = d_hi, below = 1, above = 0, atom = 0))
  }
  base_p <- BayesTools::bt_law_probability(state$law, at, state$slope, state$shift)
  base_below <- base_p$below
  mass_above_t <- base_p$above
  if (mass_above_t <= 0) return(list(density = 0, below = 1, above = 0, atom = 0))

  d_f <- if (identical(need, "probability")) 0 else {
    law_s <- list(root = state$law, slope = state$slope, shift = state$shift, alpha = alpha, beta = beta)
    .beta_product_scale_density_one(law_s, at)
  }
  if (identical(need, "density")) {
    return(list(density = d_f, below = 0, above = 0, atom = 0))
  }

  q_base <- c(1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99,
              1 - 1e-4, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
  t_q_base <- sort(unique(state$shift + state$slope * BayesTools::bt_quantile(state$law, q_base)))
  t_q_base <- t_q_base[is.finite(t_q_base) & t_q_base > t_lo & t_q_base < t_hi]
  t_999 <- sort(state$shift + state$slope * BayesTools::bt_quantile(state$law, c(0.001, 0.999)))[2L]
  asymp_lo <- .root_endpoint_asymptotic(state$law, state$slope, state$shift, "lower")
  asymp_hi <- .root_endpoint_asymptotic(state$law, state$slope, state$shift, "upper")
  q_lo <- if (is.finite(asymp_lo$order) && asymp_lo$order < 1) min(64, max(2, 2 / asymp_lo$order)) else 2
  q_hi <- if (is.finite(asymp_hi$order) && asymp_hi$order < 1) min(64, max(2, 2 / asymp_hi$order)) else 2
  sp_s <- .beta_product_s_spec(at, state$law, state$slope, state$shift, t_lo, t_hi, t_q_base, t_999)
  if (t_lo > at && t_lo < 2 * at) sp_s$s_lo <- 2 * log1p((t_lo - at) / at)
  if (is.finite(t_hi) && t_hi < 2 * at) {
    sp_s$s_hi <- 2 * log1p((t_hi - at) / at)
    sp_s$finite_cap <- sp_s$s_hi
  }

  is_reduced <- length(alpha) == 1L || .is_iid_beta_one(alpha, beta)
  b_eff <- if (length(alpha) == 1L) beta[1L] else length(alpha)
  q_s0_cdf <- min(64, max(1, ceiling(2 / b_eff)))
  has_lo_end <- sp_s$s_lo > 0 || (is.finite(t_lo) && t_lo == at)
  q_first <- if (sp_s$s_lo == 0 && is.finite(t_lo) && t_lo == at) max(q_s0_cdf, q_lo) else q_s0_cdf

  if (is_reduced) {
    # Anchor s-coordinate panels at BOTH root quantiles and share quantiles
    # S = -log(U), plus a geometric ladder from s_lo, so sharp lower- or
    # upper-tail peaks in f_T(at * exp(s / 2)) * F_U(exp(-s)) are always resolved.
    # When b_eff < 1, avoid sub-machine-epsilon knots inside the s = 0 power-law
    # region (which q_first already resolves on panel 1) and anchor only the
    # exponential decay scale 1 / alpha[1L].
    q_u_lo <- c(1e-6, 1e-4, 1e-2, 0.1, 0.5)
    q_u_hi <- c(0.9, 1 - 1e-2, 1 - 1e-4, 1 - 1e-6)
    s_u_q <- if (length(alpha) == 1L) {
      if (beta[1L] < 1) {
        c(0.5, 2, 8, 20) / alpha[1L]
      } else {
        w_lo <- stats::qbeta(q_u_lo, beta[1L], alpha[1L], lower.tail = TRUE)
        u_hi <- stats::qbeta(1 - q_u_hi, alpha[1L], beta[1L], lower.tail = TRUE)
        c(-log1p(-w_lo), -log(u_hi))
      }
    } else {
      stats::qgamma(c(q_u_lo, q_u_hi), shape = length(alpha), rate = alpha[1L])
    }
    s_root_all <- if (length(t_q_base)) {
      tq_hi <- t_q_base[t_q_base > max(at, t_lo)]
      if (length(tq_hi)) ifelse(tq_hi < 2 * at, 2 * log1p((tq_hi - at) / at), 2 * (log(tq_hi) - log(at))) else numeric(0)
    } else numeric(0)
    if (!is.finite(sp_s$s_hi)) {
      s_fin_root <- s_root_all[is.finite(s_root_all) & s_root_all <= 1200]
      if (length(s_fin_root)) sp_s$finite_cap <- max(sp_s$finite_cap, max(s_fin_root))
    }
    s_ladder <- sp_s$s_lo + c(0.05, 0.2, 0.5, 1, 2, 4, 8, 16, 32)
    extra_s <- c(sp_s$breaks, s_root_all, s_u_q, s_ladder)
    tol_b <- 1e-12 * max(1, sp_s$finite_cap - sp_s$s_lo)
    lo_guard <- if (has_lo_end && is.finite(asymp_lo$order) && asymp_lo$order < 1) {
      sp_s$s_lo + 0.15 * min(1, sp_s$finite_cap - sp_s$s_lo)
    } else if (sp_s$s_lo == 0 && b_eff < 1) {
      min(0.15 * min(1, sp_s$finite_cap - sp_s$s_lo), 0.25 / alpha[1L])
    } else sp_s$s_lo + tol_b
    hi_guard <- if (is.finite(sp_s$s_hi) && is.finite(asymp_hi$order) && asymp_hi$order < 1) {
      sp_s$s_hi - 0.15 * min(1, sp_s$s_hi - sp_s$s_lo)
    } else sp_s$finite_cap - tol_b
    extra_s <- extra_s[is.finite(extra_s) & extra_s > lo_guard & extra_s < hi_guard]
    raw_br <- sort(unique(c(sp_s$s_lo, extra_s, sp_s$finite_cap)))
    if (length(raw_br) > 2L) {
      keep_br <- rep(TRUE, length(raw_br))
      last_kept <- raw_br[1L]
      for (idx in 2L:(length(raw_br) - 1L)) {
        if (raw_br[idx] - last_kept <= 1e-12 * max(1, raw_br[idx])) {
          keep_br[idx] <- FALSE
        } else {
          last_kept <- raw_br[idx]
        }
      }
      raw_br <- raw_br[keep_br]
    }
    if (length(raw_br) == 2L && is.finite(sp_s$s_hi)) {
      raw_br <- c(sp_s$s_lo, 0.5 * (sp_s$s_lo + sp_s$s_hi), sp_s$s_hi)
    }
    sp_s$breaks <- raw_br
  }

  eval_reduced_s_tails <- function(s, delta_hi = NULL, delta_lo = NULL) {
    n_s <- length(s)
    abv <- numeric(n_s)
    bel <- numeric(n_s)
    t_raw <- at * exp(0.5 * s)
    if (is.null(delta_hi) && is.finite(sp_s$s_hi)) {
      delta_hi <- t_hi * (-expm1(-0.5 * pmax(0, sp_s$s_hi - s)))
    }
    if (is.null(delta_lo) && has_lo_end) {
      delta_lo <- t_lo * expm1(0.5 * pmax(0, s - sp_s$s_lo))
    }
    in_hi <- if (is.finite(t_hi)) (is.finite(delta_hi) & delta_hi > 0) else is.finite(t_raw)
    in_lo <- if (is.finite(t_lo)) (if (is.null(delta_lo)) t_raw >= t_lo else (is.finite(delta_lo) & delta_lo > 0)) else is.finite(t_raw)
    ok <- is.finite(s) & s > 0 & is.finite(t_raw) & in_hi & in_lo
    if (!any(ok)) return(list(above = abv, below = bel))
    idx_ok <- which(ok)
    t_val <- pmin(t_hi, pmax(t_lo, t_raw[idx_ok]))
    lt <- .eval_root_log_density_t(state$law, state$slope, state$shift, t_val,
                                   asymp_hi = asymp_hi, delta_hi = if (!is.null(delta_hi)) delta_hi[idx_ok],
                                   asymp_lo = asymp_lo, delta_lo = if (!is.null(delta_lo)) delta_lo[idx_ok])
    s_ok <- s[idx_ok]
    if (length(alpha) == 1L) {
      a1 <- alpha[1L]; b1 <- beta[1L]
      om_e <- -expm1(-s_ok)
      lp_abv <- stats::pbeta(om_e, b1, a1, lower.tail = TRUE, log.p = TRUE)
      tiny_abv <- om_e == 0 & s_ok > 0
      if (any(tiny_abv)) {
        lp_abv[tiny_abv] <- b1 * log(s_ok[tiny_abv]) - log(b1) - lbeta(a1, b1)
      }
      big_s <- s_ok > 500
      lp_bel <- numeric(length(s_ok))
      if (any(!big_s)) {
        lp_bel[!big_s] <- stats::pbeta(exp(-s_ok[!big_s]), a1, b1, lower.tail = TRUE, log.p = TRUE)
      }
      if (any(big_s)) {
        lp_bel[big_s] <- -a1 * s_ok[big_s] - log(a1) - lbeta(a1, b1)
      }
    } else {
      d_g <- length(alpha); r_g <- alpha[1L]
      lp_abv <- stats::pgamma(s_ok, shape = d_g, rate = r_g, lower.tail = TRUE, log.p = TRUE)
      lp_bel <- stats::pgamma(s_ok, shape = d_g, rate = r_g, lower.tail = FALSE, log.p = TRUE)
    }
    base_l <- log(0.5 * at) + 0.5 * s_ok + lt
    val_abv <- base_l + lp_abv
    fin_abv <- is.finite(val_abv)
    if (any(fin_abv)) abv[idx_ok[fin_abv]] <- exp(val_abv[fin_abv])
    val_bel <- base_l + lp_bel
    fin_bel <- is.finite(val_bel)
    if (any(fin_bel)) bel[idx_ok[fin_bel]] <- exp(val_bel[fin_bel])
    list(above = abv, below = bel)
  }

  eval_reduced_s_gl <- function(n_half) {
    gl <- .gl_unit_rule(n_half)
    br <- sp_s$breaks
    nb <- length(br) - 1L
    n_tot <- nb + as.integer(!is.finite(sp_s$s_hi))
    s_list <- vector("list", n_tot)
    w_list <- vector("list", n_tot)
    dhi_list <- if (is.finite(sp_s$s_hi)) vector("list", n_tot) else NULL
    dlo_list <- if (has_lo_end) vector("list", n_tot) else NULL
    for (k in seq_len(nb)) {
      a_p <- br[k]; b_p <- br[k + 1L]; span <- b_p - a_p
      if (span <= 0) next
      d_s_lo_k <- NULL
      d_s_hi_k <- NULL
      if (k == 1L && sp_s$s_lo == 0 && q_first > 1) {
        s_k <- span * gl$x^q_first
        ds_k <- span * q_first * gl$x^(q_first - 1)
        if (has_lo_end) d_s_lo_k <- s_k
        if (is.finite(sp_s$s_hi)) d_s_hi_k <- (sp_s$s_hi - b_p) + (b_p - s_k)
      } else if (k == 1L && sp_s$s_lo > 0) {
        d_s <- span * gl$x^q_lo
        s_k <- a_p + d_s
        ds_k <- span * q_lo * gl$x^(q_lo - 1)
        d_s_lo_k <- d_s
        if (is.finite(sp_s$s_hi)) d_s_hi_k <- (sp_s$s_hi - b_p) + (span - d_s)
      } else if (k == nb && is.finite(sp_s$s_hi)) {
        d_s <- span * gl$x^q_hi
        s_k <- b_p - d_s
        ds_k <- span * q_hi * gl$x^(q_hi - 1)
        d_s_hi_k <- d_s
        if (has_lo_end) d_s_lo_k <- (a_p - sp_s$s_lo) + (span - d_s)
      } else {
        d_l <- span * gl$x
        s_k <- a_p + d_l
        ds_k <- rep(span, length(gl$x))
        if (is.finite(sp_s$s_hi)) d_s_hi_k <- (sp_s$s_hi - b_p) + (span - d_l)
        if (has_lo_end) d_s_lo_k <- (a_p - sp_s$s_lo) + d_l
      }
      s_list[[k]] <- s_k
      w_list[[k]] <- ds_k * gl$w
      if (!is.null(dhi_list)) dhi_list[[k]] <- t_hi * (-expm1(-0.5 * d_s_hi_k))
      if (!is.null(dlo_list)) dlo_list[[k]] <- t_lo * expm1(0.5 * d_s_lo_k)
    }
    if (!is.finite(sp_s$s_hi)) {
      u <- gl$x
      s_k <- sp_s$finite_cap + 2 * u / (1 - u)
      s_list[[n_tot]] <- s_k
      w_list[[n_tot]] <- (2 / (1 - u)^2) * gl$w
      if (!is.null(dlo_list)) dlo_list[[n_tot]] <- t_lo * expm1(0.5 * (s_k - sp_s$s_lo))
    }
    s_all <- unlist(s_list, use.names = FALSE)
    w_all <- unlist(w_list, use.names = FALSE)
    dhi_all <- if (!is.null(dhi_list)) unlist(dhi_list, use.names = FALSE) else NULL
    dlo_all <- if (!is.null(dlo_list)) unlist(dlo_list, use.names = FALSE) else NULL
    vals <- eval_reduced_s_tails(s_all, dhi_all, dlo_all)
    add_abv <- sum(vals$above * w_all)
    add_bel <- sum(vals$below * w_all)
    c(below = base_below + add_bel, above = add_abv, add_sum = add_bel + add_abv)
  }

  eval_reduced_s_adaptive <- function() {
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_tail <- function(which_tail) {
      br <- sp_s$breaks
      nb <- length(br) - 1L
      tot_split <- 0
      tot_err <- 0
      add_p <- function(res) {
        tot_split <<- tot_split + res[["split"]]
        tot_err <<- tot_err + abs(res[["whole"]] - res[["split"]])
      }
      for (k in seq_len(nb)) {
        a_p <- br[k]; b_p <- br[k + 1L]; span <- b_p - a_p
        if (span <= 0) next
        if (k == 1L && sp_s$s_lo == 0 && q_first > 1) {
          add_p(eval_panel(function(u) {
            s_k <- span * u^q_first
            dhi <- if (is.finite(sp_s$s_hi)) t_hi * (-expm1(-0.5 * ((sp_s$s_hi - b_p) + (b_p - s_k)))) else NULL
            dlo <- if (has_lo_end) t_lo * expm1(0.5 * s_k) else NULL
            eval_reduced_s_tails(s_k, dhi, dlo)[[which_tail]] * span * q_first * u^(q_first - 1)
          }, 0, 1))
        } else if (k == 1L && sp_s$s_lo > 0) {
          add_p(eval_panel(function(u) {
            d_s <- span * u^q_lo
            dhi <- if (is.finite(sp_s$s_hi)) t_hi * (-expm1(-0.5 * ((sp_s$s_hi - b_p) + (span - d_s)))) else NULL
            eval_reduced_s_tails(a_p + d_s, dhi, t_lo * expm1(0.5 * d_s))[[which_tail]] * span * q_lo * u^(q_lo - 1)
          }, 0, 1))
        } else if (k == nb && is.finite(sp_s$s_hi)) {
          add_p(eval_panel(function(u) {
            d_s <- span * u^q_hi
            dlo <- if (has_lo_end) t_lo * expm1(0.5 * ((a_p - sp_s$s_lo) + (span - d_s))) else NULL
            eval_reduced_s_tails(b_p - d_s, t_hi * (-expm1(-0.5 * d_s)), dlo)[[which_tail]] * span * q_hi * u^(q_hi - 1)
          }, 0, 1))
        } else {
          add_p(eval_panel(function(s) {
            dhi <- if (is.finite(sp_s$s_hi)) t_hi * (-expm1(-0.5 * ((sp_s$s_hi - b_p) + (b_p - s)))) else NULL
            dlo <- if (has_lo_end) t_lo * expm1(0.5 * ((a_p - sp_s$s_lo) + (s - a_p))) else NULL
            eval_reduced_s_tails(s, dhi, dlo)[[which_tail]]
          }, a_p, b_p))
        }
      }
      if (!is.finite(sp_s$s_hi)) {
        add_p(eval_panel(function(u) {
          s_k <- sp_s$finite_cap + 2 * u / (1 - u)
          dlo <- if (has_lo_end) t_lo * expm1(0.5 * (s_k - sp_s$s_lo)) else NULL
          eval_reduced_s_tails(s_k, NULL, dlo)[[which_tail]] * 2 / (1 - u)^2
        }, 0, 1))
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      abv <- integrate_tail("above")
      bel_add <- integrate_tail("below")
      c(below = unname(base_below + bel_add), above = unname(abv), add_sum = unname(bel_add + abv))
    }, error = function(e) c(below = NA_real_, above = NA_real_, add_sum = NA_real_))
  }

  # For general non-reducible Beta products with bounded or truncated roots
  # T in [T_lo, T_hi], split u in [0, 1] at support transitions u1, u2, mapped
  # root quantiles, geometric endpoint ladders, and Beta-product quantiles.
  u1 <- if (is.finite(t_hi) && t_hi > at) min(1, (at / t_hi)^2) else if (is.finite(t_hi) && t_hi <= at) 1 else 0
  u2 <- if (t_lo > at) min(1, (at / t_lo)^2) else 1
  if (!is_reduced && u1 >= 1) return(list(density = d_f, below = 1, above = 0, atom = 0))
  u_breaks_gen <- if (!is_reduced && u2 > u1) {
    u_q <- if (length(t_q_base)) (at / t_q_base[t_q_base > at])^2 else numeric(0)
    u_base_br <- .beta_product_interval_breaks(alpha, beta, u1, u2)
    u_int <- c(u_q, u_base_br)
    u_int <- u_int[is.finite(u_int) & u_int > u1 + 1e-12 & u_int < u2 - 1e-12]
    ub <- sort(unique(c(u1, u_int, u2)))
    if (length(ub) == 2L) ub <- c(u1, 0.5 * (u1 + u2), u2)
    ub
  } else numeric(0)

  eval_cdf <- function(n_half) {
    if (is_reduced) return(eval_reduced_s_gl(n_half))
    bel <- if (u1 > 0) .beta_product_interval_mass(alpha, beta, 0, u1, n_half) else 0
    abv <- if (u2 < 1) .beta_product_interval_mass(alpha, beta, u2, 1, n_half) else 0
    if (u2 > u1) {
      gl <- .gl_unit_rule(n_half)
      a_min <- min(alpha)
      a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
      b_sum <- sum(beta)
      panel_contrib <- function(lo_p, hi_p, warp_l, warp_r) {
        if (hi_p <= lo_p) return(c(0, 0))
        if (warp_r && hi_p == 1) {
          s_hi_p <- -log(lo_p)
          qw <- min(64, max(1, 2 / b_sum))
          ss <- s_hi_p * gl$x^qw
          lds <- log(s_hi_p) + log(qw) + (qw - 1) * log(gl$x)
          lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, ss, log_scale = TRUE)
          use <- is.finite(lp)
          if (!any(use)) return(c(0, 0))
          wt <- exp(lp[use] + lds[use]) * gl$w[use]
          t_arg <- at * exp(0.5 * ss[use])
          p_res <- BayesTools::bt_law_probability(state$law, t_arg, state$slope, state$shift)
          return(c(sum(wt * p_res$below), sum(wt * p_res$above)))
        }
        sp_w <- hi_p - lo_p
        if (warp_l) {
          pw <- min(32, max(2, (a_mult + 1.5) / a_min))
          uu <- lo_p + sp_w * gl$x^pw
          ldu <- log(sp_w) + log(pw) + (pw - 1) * log(gl$x)
        } else {
          uu <- lo_p + sp_w * gl$x
          ldu <- rep(log(sp_w), length(gl$x))
        }
        lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
        use <- is.finite(lp)
        if (!any(use)) return(c(0, 0))
        wt <- exp(lp[use] + ldu[use]) * gl$w[use]
        p_res <- BayesTools::bt_law_probability(state$law, at / sqrt(uu[use]), state$slope, state$shift)
        c(sum(wt * p_res$below), sum(wt * p_res$above))
      }
      nb <- length(u_breaks_gen) - 1L
      for (k in seq_len(nb)) {
        pk <- panel_contrib(u_breaks_gen[k], u_breaks_gen[k + 1L], k == 1L && u1 == 0, k == nb && u2 == 1)
        bel <- bel + pk[1L]
        abv <- abv + pk[2L]
      }
    }
    c(below = bel, above = abv, add_sum = NA_real_)
  }

  eval_general_adaptive <- function() {
    a_min <- min(alpha)
    a_mult <- sum(abs(alpha - a_min) <= 1e-12 * max(1, a_min))
    b_sum <- sum(beta)
    pw <- min(32, max(2, (a_mult + 1.5) / a_min))
    qw <- min(64, max(1, 2 / b_sum))
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_side <- function(which_tail) {
      tot_split <- if (identical(which_tail, "below") && u1 > 0) {
        .beta_product_interval_mass(alpha, beta, 0, u1, 192L)
      } else if (identical(which_tail, "above") && u2 < 1) {
        .beta_product_interval_mass(alpha, beta, u2, 1, 192L)
      } else 0
      tot_err <- 0
      if (u2 > u1) {
        nb <- length(u_breaks_gen) - 1L
        for (k in seq_len(nb)) {
          lo_p <- u_breaks_gen[k]; hi_p <- u_breaks_gen[k + 1L]
          if (hi_p <= lo_p) next
          if (k == nb && u2 == 1 && hi_p == 1) {
            s_hi_p <- -log(lo_p)
            res <- eval_panel(function(x) {
              ss <- s_hi_p * x^qw
              lds <- log(s_hi_p) + log(qw) + (qw - 1) * log(x)
              lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, ss, log_scale = TRUE)
              out <- numeric(length(x))
              use <- is.finite(lp)
              if (any(use)) {
                p_res <- BayesTools::bt_law_probability(state$law, at * exp(0.5 * ss[use]), state$slope, state$shift)
                out[use] <- exp(lp[use] + lds[use]) * p_res[[which_tail]]
              }
              out
            }, 0, 1)
          } else if (k == 1L && u1 == 0) {
            sp_w <- hi_p - lo_p
            res <- eval_panel(function(x) {
              uu <- lo_p + sp_w * x^pw
              ldu <- log(sp_w) + log(pw) + (pw - 1) * log(x)
              lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
              out <- numeric(length(x))
              use <- is.finite(lp)
              if (any(use)) {
                p_res <- BayesTools::bt_law_probability(state$law, at / sqrt(uu[use]), state$slope, state$shift)
                out[use] <- exp(lp[use] + ldu[use]) * p_res[[which_tail]]
              }
              out
            }, 0, 1)
          } else {
            res <- eval_panel(function(uu) {
              lp <- BayesTools::bt_beta_product_log_pdf(alpha, beta, uu)
              out <- numeric(length(uu))
              use <- is.finite(lp)
              if (any(use)) {
                p_res <- BayesTools::bt_law_probability(state$law, at / sqrt(uu[use]), state$slope, state$shift)
                out[use] <- exp(lp[use]) * p_res[[which_tail]]
              }
              out
            }, lo_p, hi_p)
          }
          tot_split <- tot_split + res[["split"]]
          tot_err <- tot_err + abs(res[["whole"]] - res[["split"]])
        }
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      c(below = unname(integrate_side("below")), above = unname(integrate_side("above")), add_sum = NA_real_)
    }, error = function(e) c(below = NA_real_, above = NA_real_, add_sum = NA_real_))
  }

  cdf_ok <- function(old, new, tol) {
    pair_new <- new[c("below", "above")]
    pair_old <- old[c("below", "above")]
    if (any(!is.finite(pair_new))) return(FALSE)
    tot <- sum(pair_new)
    if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
    if (is_reduced && mass_above_t > 1e-280) {
      add_sum <- new["add_sum"]
      if (!is.finite(add_sum) || abs(add_sum - mass_above_t) > max(10 * tol, 1e-4) * mass_above_t) {
        return(FALSE)
      }
    }
    all(abs(pair_new - pair_old) <= tol * pmax(1e-290, abs(pair_new)))
  }
  c_c <- eval_cdf(48L); c_f <- eval_cdf(96L)
  settled <- cdf_ok(c_c, c_f, 1e-6)
  if (!settled) {
    c_c <- c_f; c_f <- eval_cdf(192L)
    settled <- cdf_ok(c_c, c_f, 1e-5)
  }
  if (!settled) {
    s_ad <- if (is_reduced) eval_reduced_s_adaptive() else eval_general_adaptive()
    pair_ad <- s_ad[c("below", "above")]
    mass_ok <- !is_reduced || mass_above_t <= 1e-280 ||
      (is.finite(s_ad["add_sum"]) && abs(s_ad["add_sum"] - mass_above_t) <= 1e-4 * mass_above_t)
    if (all(is.finite(pair_ad)) && abs(sum(pair_ad) - 1) <= 1e-4 && mass_ok) {
      c_f <- s_ad
      settled <- TRUE
    }
  }
  if (!settled) {
    .density_stop("A nested prior probability failed convergence or mass-conservation checks.", kind = "method")
  }
  tot_f <- unname(c_f["below"] + c_f["above"])
  list(density = d_f, below = unname(c_f["below"]) / tot_f,
       above = unname(c_f["above"]) / tot_f, atom = 0)
}

# Exact 1D C++20 log-Beta convolution for arbitrary nested allocation depth.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Region tests with general allocation fractions
#'
#' Integrates non-beta or truncated paths for `.scalar_probability()`.
#'
#' @section Model and estimand of a region under nested allocation:
#' For independent continuous split laws and independent root \eqn{T},
#' the event is \eqn{T\sqrt{\prod_i U_i}<x} or its strict reverse.
#'
#' @section Derivation:
#' 1. Delegate full beta products to `.beta_product_probability()`. Otherwise
#'    construct independent quadrature nodes using `BayesTools::bt_quantile()`
#'    on each split at \eqn{p=u^2(3-2u)}, with weight factor \eqn{6u(1-u)}.
#'    A reversed split uses \eqn{1-Q(1-p)}. Multiply node values and masses
#'    separately to form `product` and `weight`.
#' 2. For a fixed root integrate all but the last fraction. If their product
#'    is \eqn{v}, use `BayesTools::bt_cdf()` for the final law at
#'    \eqn{x^2/(T^2v)}, complementing both argument and CDF for a reversed split.
#' 3. Otherwise integrate all splits. At \eqn{x/\sqrt v} use
#'    `BayesTools::bt_law_probability()` with the root law and affine map.
#'    For two fractions the density also takes the factor \eqn{1/\sqrt v}.
#'    Compare successive orders for each returned quantity.
#'
#' @section What must not change:
#' Limit this fallback to four numerical dimensions. An unavailable density is not zero evidence.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-milestone6-allocations.R`
#'
#' @param state Scalar case with nested fractions.
#' @param at SD threshold.
#' @param need Requested fields for the beta product method.
#' @return Strict tails, atom mass and density where available.
#' @noRd
.deep_probability <- function(state, at, need = "all") {
  parts <- c(list(state$split, state$secondary), state$additional)
  count <- length(parts)
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  fixed <- state$slope == 0
  if (at == 0) {
    return(list(density = .multi_split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  shapes <- .extract_beta_shapes(parts)
  if (!is.null(shapes)) {
    return(.beta_product_probability(state, shapes, at, need = need))
  }

  # Fallback for truncated or non-Beta splits (up to 4 dimensions).
  if (fixed && at / state$shift >= 1) return(list(density = 0, below = 1, above = 0, atom = 0))
  dimension <- count - as.integer(fixed)
  if (dimension > 4L) .density_stop("The nested region needs more than four numerical dimensions.", kind = "method")
  compute <- function(n) {
    gl <- .gl_unit_rule(n)
    u <- gl$x
    mass <- 6 * u * (1 - u) * gl$w
    product <- weight <- 1
    for (i in seq_len(dimension)) {
      q_p <- u^2 * (3 - 2 * u)
      x <- if (isTRUE(parts[[i]]$reverse)) 1 - BayesTools::bt_quantile(parts[[i]]$law, 1 - q_p) else {
        BayesTools::bt_quantile(parts[[i]]$law, q_p)
      }
      product <- as.vector(outer(product, x))
      weight <- as.vector(outer(weight, mass))
    }
    if (!fixed && count == 2L) {
      rt <- sqrt(product)
      p <- BayesTools::bt_law_probability(state$law, at / rt, state$slope, state$shift)
      return(c(below = sum(weight * p$below), above = sum(weight * p$above),
               density = sum(weight * p$density / rt)))
    }
    if (fixed) {
      val <- (at / state$shift)^2 / product
      p_bel <- if (isTRUE(parts[[count]]$reverse)) {
        1 - BayesTools::bt_cdf(parts[[count]]$law, 1 - val)
      } else {
        BayesTools::bt_cdf(parts[[count]]$law, val)
      }
      return(c(below = sum(weight * p_bel), above = sum(weight * (1 - p_bel))))
    }
    p <- BayesTools::bt_law_probability(state$law, at / sqrt(product), state$slope, state$shift)
    c(below = sum(weight * p$below), above = sum(weight * p$above))
  }
  n <- if (dimension == 4L) 24L else 48L
  coarse <- compute(n)
  fine <- compute(2L * n)
  resolved <- function(x, y) all(is.finite(y) & abs(y - x) <= 1e-6 * pmax(1, abs(y)))
  if (!resolved(coarse, fine) && dimension <= 2L) {
    coarse <- fine
    fine <- compute(4L * n)
  }
  if (!resolved(coarse, fine)) {
    .density_stop("A nested prior probability is unstable across resolutions.", kind = "method")
  }
  list(density = unname(fine["density"]), below = unname(fine["below"]), above = unname(fine["above"]), atom = 0)
}

# Names on the within-block split are distinct from the label of the
# random formula. Resolve the parent's total before its children.
.component_fields <- function(a) {
  result <- list()
  keys <- names(a$mv$blocks)
  for (j in seq_along(a$mv$components)) {
    plan <- a$mv$components[[j]]
    if (is.null(plan$allocation_name)) next
    prefix <- paste0(plan$allocation_name, ": ")
    for (sd in c("tau", "tau2")) {
      field <- paste0(sd, if (.mean_variance_anchor(a, j)) "_common" else "")
      result[[paste0(prefix, sd, "_total")]] <- list(key = keys[j], index = j, field = field)
    }
    for (field in paste0("tau2_prop(", .sd_labels(plan), ")")) {
      result[[paste0(prefix, field)]] <- list(key = keys[j], index = j, field = field)
    }
  }
  result
}

# Resolve aliases within one declared covariance block before mapping the
# local primitive IDs to fitted draw columns. Equal labels in two blocks
# never imply equal random effects.
.correlation_aliases <- function(plan) {
  if (length(plan$units)) return(.exchangeable_labels(plan))
  if (!is.null(plan$cor_id)) {
    labels <- c(plan$cor_label, "rho")
    if (plan$type %in% c("cs", "hcs")) {
      pairs <- which(lower.tri(diag(length(plan$labels))), arr.ind = TRUE)
      labels <- c(labels, paste0("rho(", plan$labels[pairs[, 2L]], ",", plan$labels[pairs[, 1L]], ")"))
    }
    return(unique(labels))
  }
  names(.cpc_labels(plan))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Correlation in a named covariance block
#'
#' Binds a correlation selector to its fitted coordinates for `.block_target()`.
#'
#' @section Model and estimand of a block correlation:
#' For Gaussian coefficients with covariance \eqn{\Sigma} on the requested
#' basis, a pair has correlation \eqn{\Sigma_{ij}/\sqrt{\Sigma_{ii}\Sigma_{jj}}}
#' when both variances are positive. For exchangeable units, `rho` correlates
#' signed level contrasts and `rho_total` measures the multiple correlation
#' with the unit's orthogonal directions. `.unit_target()` keeps finite projections.
#' Other selectors require open block gates and a positive root SD or, for
#' explicit SDs, both selected axes positive in an unstructured block and
#' at least one positive axis in other structures.
#'
#' @section Derivation:
#' 1. With identity correlation among \eqn{k} directions, the squared
#'    projection is \eqn{\rho_{\rm total}^2=\sum_{j=1}^k r_j^2} for pair
#'    correlations \eqn{r_j}. One direction gives \eqn{|r_1|}. In the
#'    identity-leading LKJ vine on \eqn{p} axes, `.unit_law()` gives the
#'    square a \eqn{\mathrm{Beta}(k/2,\eta+(p-k-1)/2)} law for shape \eqn{\eta}.
#' 2. Otherwise intersect the path gates with `.root_positive_event()` or
#'    `.axis_correlation_event()`. A common positive scale cancels. Map the
#'    rotated, direct or `.cpc_target()` coordinates through `ids` and attach
#'    the eligible rows.
#'
#' @section What must not change:
#' Keep the selected block's prior and draw columns together even when labels repeat.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-exchangeable.R`
#'
#' @param a Prepared analysis.
#' @param block Qualified correlation selector.
#' @param standardized Whether to retain fitted units.
#' @return Scalar target for the selected correlation.
#' @noRd
.block_correlation <- function(a, block, standardized) {
  plan <- a$mv$components[[block$index]]
  if (!block$field %in% .correlation_aliases(plan)) .invalid("No such correlation in the named random block.")
  ids <- a$mv$component_plan$ids[[block$index]]
  name <- paste0(block$key, ": ", block$field)
  if (length(plan$units)) return(.unit_target(a,plan,block$field,name,standardized,block$index))
  rows <- if (!is.null(a$draws)) {
    root <- if (is.null(a$component_scale)) "tau" else {
      a$component_scale$roots[[a$component_scale$block_root[block$index]]]$id
    }
    gate <- if (length(a$mv$gate_paths)) a$mv$gate_paths[[block$key]] else a$mv$switches[block$key]
    gate <- gate[!is.na(gate)]
    enabled <- if (length(gate)) rowSums(a$events[, gate, drop = FALSE]) == length(gate) else rep(TRUE, nrow(a$events))
    if (length(plan$axis_ids)) {
      enabled & .axis_correlation_event(a, plan, block$field)
    } else {
      enabled & .root_positive_event(a, root)
    }
  }
  context <- list(mv = list(structure = plan), priors = plan$laws)
  rotated <- .rotated_correlation(context, block$field, standardized)
  if (!is.null(rotated)) {
    s <- rotated$cases[[1L]]
    s$id <- unname(ids[s$id])
    s$rotation$id <- ids[[s$rotation$id]]
    if (!is.null(s$allocation)) s$allocation$id <- s$id
    s$rows <- rows
  } else if (!is.null(plan$cor_id)) {
    id <- ids[[plan$cor_id]]
    s <- .scalar_case(id, a$priors[[id]], rows, 1)
  } else {
    context$draws <- if (!is.null(a$draws)) .mv_block_draws(a, a$draws, block$index)
    if (is.null(context$draws)) .density_stop("Conditional correlations need fitted draws.", kind = "method")
    s <- .cpc_target(context, block$field, standardized, rows)$cases[[1L]]
    s$id <- ids[[s$id]]
  }
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = list(s), power = 1L, offset = 0)
}
