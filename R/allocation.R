# Resolve variance ownership in formula order. Each split has one primitive
# per nonterminal child. The evaluated R expressions and JAGS code share
# the same tree, including nested groups and post-allocation switches.
.allocation_input <- function(expr) {
  tryCatch(expr, BayesTools_allocation_error = function(e) .invalid(conditionMessage(e)))
}

.allocation_alpha <- function(law, labels) .allocation_input(BayesTools::bt_allocation_weights(law, labels))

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
