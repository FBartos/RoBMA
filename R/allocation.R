# Resolve variance ownership in formula order. Each split has one primitive
# per nonterminal child. The evaluated R expressions and JAGS code share
# the same tree, including nested groups and post-allocation switches.
.allocation_alpha <- function(law, labels) {
  if (is.null(law)) return(rep(1, length(labels)))
  if (inherits(law, "bt_dirichlet")) law <- law$parameters$alpha
  if (!is.numeric(law) || !length(law) || any(!is.finite(law) | law <= 0)) {
    .invalid("Use a Dirichlet law with positive concentrations for each split.")
  }
  if (!is.null(names(law))) {
    if (anyDuplicated(names(law)) || !setequal(names(law), labels)) .invalid("Unknown allocation labels.")
    law <- unname(law[labels])
  }
  if (length(law) == 1L) law <- rep(law, length(labels))
  if (length(law) != length(labels)) .invalid("The Dirichlet prior must match the number of children.")
  law
}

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

.allocation_tree <- function(forms, keys, settings) {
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
  if (!length(block)) {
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
    parent <- vapply(block, function(d) is.null(d$parent), logical(1))
    if (sum(parent) != 1L) .invalid("Specify one root for the block allocation tree.")
    entry <- block[[which(parent)]]
    if (!is.null(entry$sd)) {
      if (!is.null(root)) .invalid("The same allocation root has two SD priors.")
      root <- entry$sd
    }
    visited <- character()
    walk <- function(node, weight, path = list()) {
      if (node$name %in% visited) .invalid("Cycle in variance allocations.")
      visited <<- c(visited, node$name)
      if (!is.null(node$sd_source)) .unsupported("An external variance source")
      terms <- if (is.null(node$terms)) keys else node$terms
      children <- if (is.null(names(terms))) terms else names(terms)
      if (!length(children) || anyNA(children) || anyDuplicated(children)) .invalid("Name each component once.")
      split <- .split_variance(children, node$weights, paste0("allocation", length(visited)))
      laws <<- c(laws, split$laws)
      if (!is.null(node$inclusion)) {
        inc <- node$inclusion
        if (!is.list(inc) || !length(inc) || is.null(names(inc)) || anyDuplicated(names(inc)) ||
            !all(names(inc) %in% children)) .invalid("Name each inclusion law by its allocation child.")
        for (key in names(inc)) {
          law <- inc[[key]]
          if (!inherits(law,"bt_law") || !law$distribution %in% c("point","beta") ||
              law$lower < 0 || law$upper > 1) .invalid("Use a Bernoulli probability or a beta prior for inclusion.")
          probability <- if (law$distribution == "point") law$lower else {
            # Integrate the Bernoulli probability analytically before
            # sampling its one switch. Multiplication by p increments
            # the beta shape and changes the truncation normalizer.
            a <- law$parameters$alpha
            b <- law$parameters$beta
            mass <- function(shape) {
              lo <- stats::pbeta(law$lower,shape,b)
              if (lo < .5) stats::pbeta(law$upper,shape,b) - lo else
                stats::pbeta(law$lower,shape,b,lower.tail=FALSE) -
                  stats::pbeta(law$upper,shape,b,lower.tail=FALSE)
            }
            p <- (a/(a+b)) * mass(a+1)/mass(a)
            if (!is.finite(p)) .invalid("The inclusion probability cannot be represented. Widen its beta truncation.")
            p
          }
          if (probability <= 0 || probability >= 1) .invalid("Use inclusion probabilities strictly between zero and one.")
          id <- paste0("allocationGate", length(gates) + 1L)
          gates[[id]] <<- list(label=key, probability=probability, law=law, action=node$gate_action)
          split$values[[key]] <- substitute(a*g, list(a=split$values[[key]],g=as.name(id)))
          split$children[[key]]$gate <- id
        }
      }
      multiplier <- if (node$scale == "mean_variance") length(children) else 1
      for (k in seq_along(terms)) {
        amount <- substitute(a * b * n, list(a = weight, b = split$values[[k]], n = multiplier))
        nested <- Filter(function(d) identical(d$parent$name, node$name) &&
                          identical(d$parent$component, children[k]), block)
        if (length(nested) > 1L) .invalid("Only one child can consume an allocated variance.")
        step <- split$children[[k]]
        step$name <- node$name
        step$label <- children[[k]]
        step$multiplier <- multiplier
        next_path <- c(path, list(step))
        if (length(nested)) walk(nested[[1L]], amount, next_path) else {
          key <- terms[[k]]
          if (!key %in% keys || !is.null(values[[key]])) .invalid("A variance must belong to one known random block.")
          values[[key]] <<- amount
          paths[[key]] <<- next_path
        }
      }
    }
    walk(entry, 1)
    if (any(vapply(values, is.null, logical(1))) || length(visited) != length(block)) {
      .invalid("The allocation must connect every declared random block to its root.")
    }
  }
  list(values = values, paths = paths, laws = laws, root = root, within = within, owners = owners, labels = labels, gates = gates)
}

.kernel_plan <- function(forms, blocks, settings, data, standardize, coding) {
  keys <- names(blocks)
  tree <- .allocation_tree(forms, keys, settings)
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
      if (!is.null(node$sd) || !is.null(node$sd_source)) .invalid("A coefficient split already has an SD.")
      if (!is.null(node$parent)) {
        step <- tree$paths[[key]][[length(tree$paths[[key]])]]
        if (!identical(node$parent$name,step$name) || !identical(node$parent$component,step$label)) {
          .invalid("The parent reference must resolve to the variance of the targeted random block.")
        }
      }
      node$parent <- NULL
      node
    }
    if (length(settings$allocation) && (!is.null(config$sd) || !is.null(config$covariance$sd))) {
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
