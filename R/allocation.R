# Resolve variance ownership in formula order. Each split has one primitive
# per nonterminal child. The evaluated R expressions and JAGS code share
# the same tree, including nested groups and post-allocation switches.
.allocation_input <- function(expr) {
  tryCatch(expr, BayesTools_allocation_error = function(e) .invalid(conditionMessage(e)))
}

.allocation_alpha <- function(law, labels) .allocation_input(BayesTools::bt_allocation_weights(law, labels))

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance shares of siblings
#'
#' Constructs the beta coordinates used for a split and the marginal law of each child.
#'
#' @section Model and estimand of a Dirichlet split:
#' For \eqn{K} children of one parent let \eqn{w_j} be the fraction
#' of its variance assigned before gating. In label order the joint law is
#' \deqn{p(w)=\frac{\Gamma(A_1)}{\prod_{j=1}^K\Gamma(\alpha_j)}\prod_{j=1}^K w_j^{\alpha_j-1},\qquad A_j=\sum_{k=j}^K\alpha_k,\qquad w_K=1-\sum_{j<K}w_j.}
#' The density is on the first \eqn{K-1} simplex coordinates.
#'
#' @section Derivation:
#' 1. `.allocation_alpha()` passes `weights` and `labels` to
#'    `BayesTools::bt_allocation_weights()` for ordered concentrations
#'    `alpha`, one per child by default.
#' 2. Start with \eqn{R_1=1} (`remaining`). Set \eqn{w_j=R_j b_j}
#'    (`values`) and \eqn{R_{j+1}=R_j(1-b_j)}. The last share is
#'    \eqn{R_K}, also giving one for a single child.
#' 3. The derivative of the first shares with respect to the fractions
#'    is triangular with determinant \eqn{\prod_{j<K}R_j}. Substitution
#'    gives the independent priors in `laws`, since each \eqn{1-b_j}
#'    enters every later share and all later diagonal derivatives.
#' \deqn{p(b)=\prod_{j<K}\frac{b_j^{\alpha_j-1}(1-b_j)^{A_{j+1}-1}}{B(\alpha_j,A_{j+1})}.}
#' 4. Putting child \eqn{j} first gives its marginal in `children`,
#'    \eqn{\mathrm{Beta}(\alpha_j,A_1-\alpha_j)} for \eqn{K>1}.
#'
#' @section What must not change:
#' The fractions are independent. The shares sum to one and are dependent.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/allocation.wl` and `maths/checks/allocation-marginals.wl`.
#' `tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-maths-declared-priors-allocation.R`.
#' @noRd
.split_variance <- function(labels, weights, prefix) {
  alpha <- .allocation_alpha(weights, labels)
  values <- setNames(vector("list", length(labels)), labels)
  remaining <- 1
  laws <- list()
  for (j in seq_len(length(labels) - 1L)) {
    id <- paste0(prefix, "share", j)
    laws[[id]] <- prior("beta", list(alpha[j], sum(alpha[(j+1):length(labels)])))
    values[[j]] <- substitute(a * b, list(a = remaining, b = as.name(id)))
    remaining <- substitute(a * (1 - b), list(a = remaining, b = as.name(id)))
  }
  values[[length(labels)]] <- remaining
  # Each child has its own marginal even when other children share
  # primitive stick coordinates. Keep the marginal at declaration time.
  children <- lapply(seq_along(labels), function(j) {
    list(id = prefix, index = j, alpha = alpha[j], beta = sum(alpha[-j]), multiplier = 1)
  })
  list(values = values, laws = laws, children = setNames(children, labels))
}

.is_auto_nested_multiform <- function(a) {
  cp <- a$mv$component_plan
  if (is.null(cp) || is.null(cp$owners) || is.null(cp$paths) || !is.null(a$mv$structure)) return(FALSE)
  if (!all(vapply(cp$paths, function(p) length(p) >= 1L && identical(p[[1L]]$id, "top"), logical(1)))) return(FALSE)
  owners <- cp$owners
  counts <- tabulate(owners, nbins = max(owners))
  length(unique(owners)) > 1L && any(counts > 1L)
}

# Allocations that do not split one SD over all random effects have separate
# SDs: one for each allocation without a parent, and one for each other block,
# which an allocation of the SDs of its coefficients can supply.
# An allocation without 'terms' covers the blocks without an SD of their own.
.allocation_roots <- function(settings, keys, has_sd) {
  nodes <- settings$allocation
  if (inherits(nodes, "bt_allocation")) nodes <- list(nodes)
  block <- vapply(nodes, function(node) identical(node$target, "block"), NA)
  own_sd <- vapply(nodes, function(node) identical(node$target, "sd_component") && is.null(node$parent) && !is.null(node$sd), NA)
  if (!any(block | own_sd) || length(keys) < 2L) return(NULL)
  open <- which(block & vapply(nodes, function(node) is.null(node$terms), NA))
  if (length(open)) {
    own <- c(names(Filter(has_sd, settings$blocks)), unlist(lapply(nodes[own_sd], `[[`, "terms")))
    nodes[[open[1L]]]$terms <- setdiff(keys, c(own, unlist(lapply(nodes[block], `[[`, "terms"))))
  }
  tree <- if (any(block)) .allocation_input(BayesTools::bt_allocation_tree(nodes[block], setNames(as.list(rep("sd", length(keys))), keys)))
  parent <- vapply(tree, `[[`, 0, "parent")
  top <- seq_along(tree)
  while (any(parent[top] > 0)) top <- ifelse(parent[top] > 0, parent[top], top)
  roots <- lapply(which(parent == 0), function(r) {
    node <- tree[[r]]$node
    list(label = node$name, sd = node$sd, allocated = TRUE,
         blocks = keys[keys %in% unlist(lapply(tree[top == r], function(s) s$terms[s$split == 0L]))])
  })
  alone <- setdiff(keys, unlist(lapply(roots, `[[`, "blocks")))
  if (length(roots) == 1L && !length(alone)) return(NULL)
  roots <- c(roots, lapply(alone, function(key) list(label = key, blocks = key, allocated = FALSE)))
  list(roots = roots[order(match(vapply(roots, function(root) root$blocks[1L], ""), keys))], allocation = nodes)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance from root to block
#'
#' Records both the expression for each variance and the splits used to obtain it.
#'
#' @section Model and estimand of the block variance multiplier:
#' Given root SD \eqn{t_r}, each child receives its assigned variance,
#' possibly removed by a gate. For a block \eqn{j} on path \eqn{P_j},
#' the variance scale before the coefficient split is
#' \deqn{t_r^2 m_j,\qquad m_j=\prod_{e\in P_j} n_e w_e I_e.}
#' Here \eqn{w_e} is a local fraction, \eqn{I_e} is one unless closed,
#' and \eqn{n_e} is the declared variance multiplier (one for total variance).
#'
#' @section Derivation:
#' 1. `.allocation_roots()` and this function pass block declarations
#'    and one SD slot per key to `BayesTools::bt_allocation_tree()`.
#'    Follow parents to identify each independent SD. Uncovered blocks
#'    with their own SD start with multiplier one.
#' 2. Without explicit splits, a shared root uses `.split_variance()`
#'    across formulas, then within each formula across its groups.
#'    Thus a formula with \eqn{k} groups among \eqn{F} formulas assigns
#'    mean fraction \eqn{1/(Fk)} to each group.
#' 3. For each declared root start `walk` at one. Multiply `weight` by
#'    the local share, gate and `node$multiplier` to obtain `amount`.
#'    Pass it to the next split or store it in `values` with its `paths`.
#'    `within` reserves coefficient splits for `.kernel_plan()`.
#'
#' @section What must not change:
#' Closing a parent zeros every descendant. No sibling gains that variance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-milestone6-allocations.R` and `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.allocation_tree <- function(forms, keys, settings, separate = FALSE) {
  declarations <- settings$allocation
  if (inherits(declarations, "bt_allocation")) declarations <- list(declarations)
  if (length(declarations)) {
    if (!is.list(declarations) || !all(vapply(declarations, inherits, logical(1), "bt_allocation"))) {
      .invalid("Supply random_variance_allocation declarations.")
    }
    names(declarations) <- vapply(declarations, function(d) d$name, "")
    if (anyDuplicated(names(declarations))) .invalid("Each variance allocation needs a unique name.")
  }
  block <- Filter(function(d) d$target == "block", declarations)
  within <- Filter(function(d) d$target == "sd_component", declarations)
  owners <- rep(seq_along(forms), lengths(lapply(forms, function(f) f$groups)))
  labels <- vapply(forms, function(f) names(f$groups)[length(f$groups)], "")
  paths <- values <- setNames(vector("list", length(keys)), keys)
  laws <- list()
  gates <- list()
  root <- settings$sd
  if (!length(block) && separate) {
    values[] <- list(1)
  } else if (!length(block)) {
    top <- .split_variance(labels, NULL, "top")
    laws <- top$laws
    for (j in seq_along(forms)) {
      nested <- .split_variance(keys[owners == j], NULL, paste0("child", j))
      laws <- c(laws, nested$laws)
      for (key in names(nested$values)) {
        values[[key]] <- substitute(a * b, list(a = top$values[[j]], b = nested$values[[key]]))
        paths[[key]] <- list(top$children[[j]], nested$children[[key]])
      }
    }
  } else {
    if (any(!vapply(block, function(d) is.null(d$sd_source), NA))) .unsupported("An external variance source")
    tree <- .allocation_input(BayesTools::bt_allocation_tree(block, setNames(as.list(rep("sd", length(keys))), keys)))
    entry <- tree[[1L]]$node
    if (!separate && !is.null(entry$sd)) {
      if (!is.null(root)) .invalid("The same allocation root has two SD priors.")
      root <- entry$sd
    }
    walk <- function(j, weight, path = list()) {
      node <- tree[[j]]
      split <- .split_variance(node$children, node$weights, paste0("allocation", j))
      laws <<- c(laws, split$laws)
      for (key in names(node$inclusion)) {
        id <- paste0("allocationGate", length(gates) + 1L)
        gates[[id]] <<- list(label=key, probability=node$inclusion[[key]], law=node$node$inclusion[[key]], action=node$node$gate_action)
        split$values[[key]] <- substitute(a*g, list(a=split$values[[key]],g=as.name(id)))
        split$children[[key]]$gate <- id
      }
      for (k in seq_along(node$children)) {
        amount <- substitute(a * b * n, list(a = weight, b = split$values[[k]], n = node$multiplier))
        step <- split$children[[k]]
        step$name <- node$node$name
        step$label <- node$children[[k]]
        step$multiplier <- node$multiplier
        next_path <- c(path, list(step))
        if (node$split[k]) walk(node$split[k], amount, next_path) else {
          values[[node$terms[k]]] <<- amount
          paths[[node$terms[k]]] <<- next_path
        }
      }
    }
    for (j in which(vapply(tree, `[[`, 0, "parent") == 0)) walk(j, 1)
    values[vapply(values, is.null, NA)] <- 1
  }
  list(values = values, paths = paths, laws = laws, root = root, within = within, owners = owners, labels = labels, gates = gates)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Covariance terms for several random blocks
#'
#' Builds one expansion for the fitted graph and for evaluation on posterior draws.
#'
#' @section Model and estimand of the allocated covariance expansion:
#' Independent Gaussian blocks contribute additively. For block \eqn{j}
#' let \eqn{D_j} contain its root SDs on the diagonal, \eqn{m_j} be
#' its block multiplier, and \eqn{\sum_k c_{jk}K_{jk}} its row covariance
#' at unit scale. The random covariance is
#' \deqn{T=\sum_{j,k}m_j c_{jk}D_j K_{jk}D_j.}
#'
#' @section Derivation:
#' 1. `.allocation_tree()` supplies `tree$values`. An intercept
#'    contributes the group kernel in `blocks` with \eqn{c_{j1}=1}.
#' 2. For coefficients, `.random_design()` supplies `plan$kernels` and
#'    `plan$expressions` including the within-block split. Substitute
#'    block-specific parameter IDs and multiply each expression by
#'    its block variance multiplier once.
#' 3. `owner` links each kernel to the block that supplies its row SDs.
#'    `.mv_covariance()` applies both diagonal factors.
#'
#' @section What must not change:
#' A cross term can have a signed coefficient. Its coefficient is not a variance fraction.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-milestone6-allocations.R`.
#' @noRd
.kernel_plan <- function(forms, blocks, settings, data, standardize, coding, separate = FALSE) {
  keys <- names(blocks)
  tree <- .allocation_tree(forms, keys, settings, separate)
  terms <- ids <- setNames(vector("list", length(keys)), keys)
  owner <- integer()
  kernels <- expressions <- list()
  laws <- tree$laws
  for (j in seq_along(keys)) {
    key <- keys[j]
    form <- forms[[tree$owners[j]]]
    config <- settings$blocks[[key]]
    if (is.null(config)) config <- random_block()
    local <- settings
    allocation <- Filter(function(d) key %in% d$terms, tree$within)
    if (length(allocation) > 1L) .invalid("Duplicate allocation for a coefficient block.")
    local$allocation <- if (length(allocation)) {
      node <- allocation[[1L]]
      if (!is.null(node$sd_source) || !is.null(node$sd) && (!separate || length(tree$paths[[key]]))) {
        .invalid("A coefficient split already has an SD.")
      }
      if (!is.null(node$parent)) {
        if (!length(tree$paths[[key]])) .invalid("The parent reference must resolve to the variance of the targeted random block.")
        step <- tree$paths[[key]][[length(tree$paths[[key]])]]
        if (!identical(node$parent$name,step$name) || !identical(node$parent$component,step$label)) {
          .invalid("The parent reference must resolve to the variance of the targeted random block.")
        }
      }
      node$parent <- NULL
      node
    }
    if (length(settings$allocation) && (!separate || length(tree$paths[[key]])) &&
        (!is.null(config$sd) || !is.null(config$covariance$sd) || length(config$terms))) {
      .invalid("An allocated block already has an SD source. Remove its local SD or the allocation.")
    }
    if (identical(form$expr, 1)) {
      if (length(allocation) || !is.null(config$cor) || !is.null(config$sd_source) || !is.null(config$terms)) {
        .invalid("An intercept has a single SD component.")
      }
      kernels <- c(kernels, list(blocks[[j]]))
      expressions <- c(expressions, list(tree$values[[j]]))
      owner <- c(owner, j)
      next
    }
    plan <- .random_design(form, data, blocks[[j]], config, local, standardize, coding)
    terms[[j]] <- plan
    fields <- names(plan$laws)
    mapped <- if (length(fields)) setNames(paste0("block", j, "_", fields), fields) else character()
    ids[[j]] <- mapped
    laws <- c(laws, setNames(plan$laws, unname(mapped)))
    substitutions <- lapply(mapped, as.name)
    for (expr in plan$expressions) {
      factor <- do.call("substitute", list(expr, substitutions))
      expressions <- c(expressions, list(substitute(a * b, list(a = tree$values[[j]], b = factor))))
    }
    kernels <- c(kernels, plan$kernels)
    owner <- c(owner, rep(j, length(plan$kernels)))
  }
  if (any(!vapply(tree$within, function(d) length(d$terms) == 1L && d$terms %in% keys, logical(1)))) {
    .invalid("Assign each SD-component split to one declared block.")
  }
  list(components = terms, owner = owner, root = tree$root,
       component_plan = list(laws = laws, shares = tree$values, paths = tree$paths, owners = tree$owners, gates = tree$gates,
                             labels = tree$labels, ids = ids, kernels = kernels, expressions = expressions))
}

.mv_block_draws <- function(a, draws, j) {
  ids <- a$mv$component_plan$ids[[j]]
  if (!length(ids)) return(matrix(numeric(), nrow(draws), 0L))
  block <- draws[, unname(ids), drop = FALSE]
  colnames(block) <- names(ids)
  block
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Block and kernel weights at each draw
#'
#' @section Model and estimand of the evaluated allocation:
#' For one draw, return the block variance multiplier \eqn{m_j} or,
#' when `expanded`, the coefficient of each kernel given the row SDs.
#' Write \eqn{c_{jk}} for the within-block coefficient of kernel \eqn{k}.
#'
#' @section Derivation:
#' 1. Evaluate `shares` by block or `expressions` by kernel. With a
#'    common SD, `.kernel_plan()` gives \eqn{m_j c_{jk}}. With component
#'    scales, `.component_scale_kernels()` gives R just \eqn{c_{jk}}
#'    because `.component_scales()` multiplies both SDs by \eqn{\sqrt{m_j}}.
#'    The graph uses root SDs and \eqn{m_j c_{jk}}.
#' 2. Multiply by the owner's formula switch only when allocation gates
#'    are absent, since `.allocation_tree()` embeds those gates already.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-maths-declared-priors-allocation.R`.
#' @noRd
.evaluate_components <- function(mv, draws, expanded) {
  plan <- mv$component_plan
  terms <- if (expanded) plan$expressions else plan$shares
  scope <- as.list(as.data.frame(draws[, c(names(plan$laws), names(plan$gates)), drop = FALSE]))
  result <- matrix(0, nrow(draws), length(terms))
  for (j in seq_along(terms)) result[,j] <- eval(terms[[j]], scope, baseenv())
  if (length(mv$switches) && !length(plan$gates)) {
    id <- if (expanded) mv$owner else seq_along(mv$blocks)
    result <- result * draws[, mv$switches[id], drop = FALSE]
  }
  result
}


# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inclusion along an allocation path
#'
#' @section Model and estimand of the allocation gates:
#' A gated child has \eqn{I_e\sim\mathrm{Bernoulli}(p_e)}. Its path
#' is active when \eqn{\prod_{e\in P_j}I_e=1}.
#'
#' @section Derivation:
#' Set `priors` and `nulls` to points at one and zero with weights
#' `p` and `1-p`, and keep every gate in `gate_paths` even though
#' `switches` identifies only the last gate of each path.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-hypothesis-allocations.R`.
#' @noRd
.bind_allocation_gates <- function(mv, variance) {
  gates <- mv$component_plan$gates
  labels <- vapply(gates, function(g) g$label, "")
  if (anyDuplicated(labels)) .invalid("Use distinct names for gated allocation children.")
  mv$gate_labels <- labels
  mv$gate_paths <- lapply(mv$component_plan$paths, function(path) {
    unlist(lapply(path, function(step) step$gate), use.names = FALSE)
  })
  keys <- names(mv$gate_paths)[lengths(mv$gate_paths) > 0L]
  mv$switches <- setNames(vapply(keys, function(key) {
    path <- mv$gate_paths[[key]]
    path[[length(path)]]
  }, ""), keys)
  for (id in names(gates)) {
    p <- gates[[id]]$probability
    variance$priors[[id]] <- prior("point", list(1), prior_weights = p)
    variance$nulls[[id]] <- prior("point", list(0), prior_weights = 1-p)
    variance$group <- c(variance$group, id)
  }
  list(mv=mv, variance=variance)
}

#' @name prior_random
#' @aliases NULL prior_random random_block random_variance_allocation allocation_ref random_covariance prior_lkj random_monitor random_new_levels random_sd_source
#' @title Random-effect prior constructors
#'
#' @description Specify random-effect priors for [brma.mv()] with
#' `prior_heterogeneity`. The `random` formula defines the grouping, design and
#' covariance family. Use `prior_random()` for shared settings and
#' `random_block()` to override them for named blocks.
#'
#' @details For one coefficient per factor level, combine `us(0 + group |
#' study)` with `contrasts = c(group = "independent")` in the study block. Use
#' `diag` for uncorrelated coefficients. Index structures such as `hcs` and
#' `ar` take index columns without contrast overrides. Plain `|` selects `us`
#' and `||` selects `diag`. The formula aliases `un` and `ar1` resolve to `us`
#' and `ar`. Block contrast settings override the shared coding for the
#' selected factors. The index structures `cs` and `hcs` can use several
#' distinct index columns. The autoregressive structures use one. An index
#' needs at least two levels, and `car` requires distinct finite numeric
#' positions.
#'
#' To check the resolved block names and completed priors before fitting, use
#' `only_priors = TRUE` and call `print_prior(x, parameter = "random")` on the
#' result.
#'
#' A correlation-only declaration leaves the default heterogeneity scale in
#' place. SD priors specified inside `prior_random()` keep their stated scale
#' when the analysis rescales its default priors. A block-specific SD overrides
#' the global default. Independent blocks draw separate SDs even when they use
#' the same prior. To specify scales, choose one source per scale. A root
#' allocation divides a variance among blocks or components. A child allocation
#' inherits one parent component. With inclusion gates, a closed component
#' contributes zero and the remaining components keep their assigned variance.
#' For example, if the two weights are 0.4 and 0.6 and only the first component
#' is included, the realized total variance is 0.4 times the parent variance.
#' The first component then has realized proportion one, provided that variance
#' is positive. Shares of realized variance are undefined when total variance
#' is zero. See [summary_heterogeneity()] for the allocation summaries.
#'
#' Several root allocations can cover disjoint sets of blocks. Blocks outside
#' those sets can have their own SDs. A block cannot receive both an allocated
#' SD and a separate SD prior. A within-block allocation divides variance among
#' the SDs of a single heterogeneous block, for example the intercept and slope
#' in `us(1 + x | study)`.
#'
#' Monitoring applies to sampled quantities. Integrated effects need not have
#' stored draws.
#'
#' Use `prior_lkj()` as the correlation prior for an unstructured coefficient
#' block. For a scalar correlation, specify an ordinary prior in
#' `random_covariance()` and state its scale. Use `random_monitor()` to request
#' latent or realized effects. The policy of `random_new_levels()` is stored with
#' the prior and does not change predictions of RoBMA. Without conditioning,
#' `predict(type = "terms")`, the default, gives the fixed location, and `type =
#' "estimate"` draws new true effects with new random effects. Conditional
#' predictions need the fitted rows.
#'
#' With total variance allocation, each active block receives its assigned
#' fraction of the parent variance. Mean variance allocation across K SD
#' components multiplies each fraction by K. Equal shares then reproduce the
#' common SD for every component. For mean variance allocation the variance
#' multiplier `tau2_mult(j)` is K times the assigned weight and the SD
#' multiplier `tau_mult(j)` is its square root. These multipliers remain
#' defined when the common scale is zero. [as_draws.brma()] distinguishes
#' variance shares and multipliers when the parent variance is zero.
#'
#' @param ... named \code{random_block()} overrides and, optionally,
#' \code{random_variance_allocation()} objects. Override names must match
#' resolved block names.
#'
#' @param sd A prior with nonnegative support for a standard deviation. In a root
#' allocation it specifies the aggregate SD.
#'
#' @param covariance a \code{random_covariance()} object. A top-level value is
#' inherited by blocks without a block-specific covariance override.
#'
#' @param cor an optional correlation prior. Use \code{prior_lkj()} for an
#' unstructured correlation matrix and an ordinary scalar prior for CS, HCS, AR1,
#' HAR, or CAR. It is a convenience alternative to \code{covariance =
#' random_covariance(cor = ...)}.
#'
#' @param monitor a \code{random_monitor()} object. In \code{prior_random()}, it
#' supplies the top-level default. In \code{random_block()}, \code{NULL} inherits
#' that default.
#'
#' @param new_levels a \code{random_new_levels()} object, stored with the prior.
#' It does not change predictions of RoBMA. In \code{random_block()},
#' \code{NULL} inherits the top-level policy.
#'
#' @param allocation a \code{random_variance_allocation()} object or list of such
#' objects. Allocations can equivalently be supplied through \code{...}, but the
#' two routes cannot be combined.
#'
#' @param parameterization Sampled representation. Blocks inherit the global
#' choice unless overridden. Options include `"auto"`, `"noncentered"`,
#' `"centered"` and `"mean_centered"`. Availability depends on the fitted
#' structure. For Gaussian models without selection, an explicit sampling
#' request needs nonsingular sampling errors. Centered coefficients require a
#' strictly positive active SD.
#'
#' @param terms In `random_block()`, a named list of SD priors or
#' `random_block(sd = ...)` declarations. Name each entry by its fitted term
#' (such as `intercept` or `x`) or coefficient. A coefficient override takes
#' precedence over the term prior, which in turn overrides the block default.
#' Supply a default or cover all SDs. For a common SD shared by several
#' coefficients, use `sd`. In `random_variance_allocation()`, supply a
#' character vector of target names. A block allocation with `NULL` terms can
#' take the remaining blocks.
#'
#' @param contrasts A contrast name or a named vector for random-coefficient
#' factors. Index families do not accept contrasts.
#'
#' @param sd_source An external scale binding from `random_sd_source()`. Do not
#' combine a binding with a prior for the same SD.
#'
#' @param name required stable allocation identifier used internally and by
#' \code{allocation_ref()}.
#'
#' @param weights an optional Dirichlet prior over allocation weights. For a
#' block allocation with explicit \code{terms}, omission creates a symmetric
#' \code{Dirichlet(1, ..., 1)} prior.
#'
#' @param parent an optional \code{allocation_ref()} selecting one component of
#' an earlier named allocation. A child allocation must not specify \code{sd} or
#' \code{sd_source}.
#'
#' @param target Use `"block"` to split variance across blocks, or
#' `"sd_component"` for the components of one heterogeneous block.
#'
#' @param scale variance normalization. \code{"total_variance"} uses
#' \code{sd_child = sd_parent * sqrt(w)}. \code{"mean_variance"} uses
#' \code{sd_child = sd_parent * sqrt(K * w)} and is available only for
#' \code{target = "sd_component"}.
#'
#' @param inclusion An optional named list of probabilities or probability
#' priors. For a block allocation, each named component receives an independent
#' Bernoulli inclusion gate.
#'
#' @param gate_action Use `"remove"`. RoBMA rejects `"redistribute"` with
#' `RoBMA_prior_gate_action`.
#'
#' @param display_name Display label of the allocation. Defaults to its name.
#'
#' @param component_names Optional labels in component order.
#'
#' @param allocation_name name of an earlier allocation referred to by
#' \code{allocation_ref()}.
#'
#' @param component component label within the referenced allocation. Named
#' allocation \code{terms} define labels. Unnamed terms use sanitized block
#' names.
#'
#' @param structure Optional covariance family: `"ID"`, `"DIAG"`, `"CS"`,
#' `"HCS"`, `"AR"` / `"AR1"`, `"HAR"`, `"CAR"`, or `"UN"` / `"US"`, in upper or
#' lower case. It must agree with the family of the formula.
#'
#' @param eta positive LKJ concentration. Values above one increasingly favor
#' correlations near zero. \code{eta = 1} is uniform over correlation matrices.
#'
#' @param cor_scale Scale of a scalar correlation prior. Use `"fisher_z"`
#' (default) for Fisher z, `"cor"` for the raw correlation or `"logit"` for the
#' logit of the relative position within the admissible interval.
#'
#' @param include_correlation whether \code{prior_lkj()} requests monitoring of
#' the semantic correlation matrix.
#'
#' @param include_primitives whether \code{prior_lkj()} requests monitoring of
#' its primitive beta coordinates. These coordinates remain internal and are not
#' added to the map's public quantities.
#'
#' @param latent Request monitoring of standardized latent effects.
#'
#' @param coefficients whether to monitor realized group-level coefficients. This
#' can be convenient for inspection but memory intensive.
#'
#' @param correlation Request monitoring of correlation matrices.
#'
#' @param lkj_primitives Request monitoring of primitive LKJ coordinates. These
#' requests do not select the columns of the draws. Use \code{include_auxiliary =
#' TRUE} in the draw converters for the primitive coordinates.
#'
#' @param method policy of BayesTools for grouping levels absent from the fitted
#' data, \code{"error"}, \code{"zero"} or \code{"sample"}. It does not change
#' predictions of RoBMA.
#'
#' @param source A single identifier for the existing scale source.
#'
#' @param shape source shape for \code{random_sd_source()}: \code{"scalar"} for
#' one node or \code{"row"} for a vector aligned with the formula rows.
#'
#' @param positive Whether the source is strictly positive in every row.
#'
#' @return `prior_random()` returns a `bt_random` declaration. The other
#' constructors return list-like declarations used in it.
#'
#' @seealso [BayesTools::prior_random()]
#'
#' @examples
#' sd_prior <- prior(
#'   "normal",
#'   parameters = list(mean = 0, sd = 0.5),
#'   truncation = list(lower = 0, upper = Inf)
#' )
#'
#' # The intercept inherits the default SD prior. The slope has its own.
#' slope_formula <- ~ us(1 + x | study)
#' slope_prior <- prior_random(
#'   sd = sd_prior,
#'   study = random_block(terms = list(x = prior("point", list(0.2))))
#' )
#'
#' # One random coefficient per group level, with unrestricted correlation.
#' random_formula <- ~ us(0 + group | study)
#' unstructured_prior <- prior_random(
#'   study = random_block(
#'     contrasts = c(group = "independent")
#'   )
#' )
#'
#' # The same coefficient basis can instead have a diagonal covariance.
#' diagonal_formula <- ~ diag(0 + group | study)
#' diagonal_prior <- prior_random(
#'   study = random_block(
#'     contrasts = c(group = "independent")
#'   )
#' )
#'
#' # RoBMA supplies the SDs when only the correlation prior is given.
#' cor_prior <- prior("normal", list(mean = 0, sd = 1))
#' hcs_prior <- prior_random(
#'   study = random_block(
#'     covariance = random_covariance(
#'       cor = cor_prior,
#'       cor_scale = "fisher_z"
#'     )
#'   )
#' )
#'
#' # Allocate one common SD scale across a block's level-specific SD components.
#' component_allocation <- random_variance_allocation(
#'   name = "heterogeneity",
#'   display_name = "",
#'   terms = "study",
#'   sd = sd_prior,
#'   weights = prior("dirichlet", list(alpha = c(1, 1))),
#'   target = "sd_component",
#'   scale = "mean_variance"
#' )
#' allocated_prior <- prior_random(
#'   study = random_block(
#'     covariance = random_covariance(cor = prior_lkj(eta = 1)),
#'     contrasts = c(group = "independent")
#'   ),
#'   allocation = component_allocation
#' )
#'
#' # A complete AR prior owns both its SD and its scalar correlation prior.
#' ar_cor_prior <- prior("normal", list(mean = 0, sd = 0.5))
#' autoregressive_prior <- prior_random(
#'   study = random_block(
#'     sd = sd_prior,
#'     covariance = random_covariance(
#'       cor = ar_cor_prior,
#'       cor_scale = "fisher_z"
#'     )
#'   )
#' )
#'
#' # Declare monitoring and the stored policy for new levels.
#' prediction_prior <- prior_random(
#'   sd = sd_prior,
#'   monitor = random_monitor(latent = TRUE, coefficients = FALSE),
#'   new_levels = random_new_levels(method = "sample")
#' )
#'
#' # Refer to an existing row of SDs.
#' external_sd <- random_sd_source("tau", shape = "row")
#' @usage
#' prior_random(
#'   ...,
#'   sd = NULL,
#'   covariance = NULL,
#'   cor = NULL,
#'   monitor = random_monitor(),
#'   new_levels = random_new_levels(),
#'   allocation = NULL,
#'   parameterization = NULL
#' )
#'
#' random_block(
#'   sd = NULL,
#'   covariance = NULL,
#'   cor = NULL,
#'   monitor = NULL,
#'   new_levels = NULL,
#'   terms = NULL,
#'   contrasts = NULL,
#'   sd_source = NULL,
#'   parameterization = NULL
#' )
#'
#' random_variance_allocation(
#'   name,
#'   terms = NULL,
#'   sd = NULL,
#'   weights = NULL,
#'   parent = NULL,
#'   target = c("block", "sd_component"),
#'   scale = c("total_variance", "mean_variance"),
#'   sd_source = NULL,
#'   inclusion = NULL,
#'   gate_action = c("remove", "redistribute"),
#'   display_name = name,
#'   component_names = NULL
#' )
#'
#' allocation_ref(allocation_name, component)
#'
#' random_covariance(
#'   structure = NULL,
#'   sd = NULL,
#'   cor = NULL,
#'   eta = NULL,
#'   cor_scale = c("fisher_z", "cor", "logit")
#' )
#'
#' prior_lkj(eta = 1, include_correlation = TRUE, include_primitives = FALSE)
#'
#' random_monitor(
#'   latent = TRUE,
#'   coefficients = FALSE,
#'   correlation = TRUE,
#'   lkj_primitives = FALSE
#' )
#'
#' random_new_levels(method = c("error", "zero", "sample"))
#'
#' random_sd_source(source, shape = c("scalar", "row"), positive = FALSE)
NULL

.validate_random_ownership <- function(prior, averaged) {
  if (!inherits(prior,"bt_random")) return(invisible(NULL))
  nodes <- prior$allocation
  if (inherits(nodes,"bt_allocation")) nodes <- list(nodes)
  for (node in nodes) {
    if (!inherits(node,"bt_allocation")) .invalid("Use random_variance_allocation declarations.")
    if (node$gate_action != "remove") {
      stop(errorCondition("Use gate_action = 'remove'. Closed random components lose their variance.",
        class=c("RoBMA_prior_gate_action","RoBMA_prior_error","RoBMA_input_error"),call=NULL))
    }
  }
  bound <- any(vapply(prior$blocks,function(b) !is.null(b$sd_source),logical(1)))
  if (averaged && (length(nodes) || bound)) {
    stop(errorCondition(paste("The model cannot add component gates to a user-supplied",
      "random-effect scale architecture. Supply a scalar slab or use brma.mv()."),
      class=c("RoBMA_prior_error","RoBMA_input_error"),call=NULL))
  }
  invisible(NULL)
}
