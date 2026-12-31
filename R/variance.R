.nested_group_factor <- function(factors) {
  if (length(factors) == 1L) return(factors[[1L]])
  codes <- lapply(factors, as.integer)
  ord <- do.call(order, codes)
  key <- do.call(paste, c(codes, list(sep = "\x1f")))
  uniq_keys <- unique(key[ord])
  first_rows <- match(uniq_keys, key)
  dot_labels <- do.call(paste, c(lapply(factors, function(f) as.character(f)[first_rows]), list(sep = ".")))
  ambiguous <- anyDuplicated(dot_labels) > 0L
  use_labels <- if (ambiguous) make.unique(dot_labels, sep = "#") else dot_labels
  out <- factor(match(key, uniq_keys), levels = seq_along(uniq_keys), labels = use_labels)
  if (ambiguous) attr(out, "ambiguous_dot_labels") <- TRUE
  out
}

# Resolve random grouping once. The same row covariance expressions are
# used in the sampled graph, the prediction law and conditional scoring.
.random_groups <- function(expr, data, env) {
  if (is.call(expr) && as.character(expr[[1L]]) %in% c("/",":")) {
    parent <- .random_groups(expr[[2L]], data, env)
    child <- .random_groups(expr[[3L]], data, env)
    if (length(child) != 1L) .invalid("Use a left-associated grouping expression.")
    name <- paste(names(child), names(parent)[1L], sep = "_")
    p_facs <- attr(parent[[1L]], "group_factors", exact = TRUE)
    if (is.null(p_facs)) p_facs <- list(parent[[1L]])
    c_facs <- attr(child[[1L]], "group_factors", exact = TRUE)
    if (is.null(c_facs)) c_facs <- list(child[[1L]])
    all_facs <- c(p_facs, c_facs)
    nested <- .nested_group_factor(all_facs)
    attr(nested, "group_columns") <- c(attr(parent[[1L]], "group_columns", exact = TRUE),
                                       attr(child[[1L]], "group_columns", exact = TRUE))
    attr(nested, "group_factors") <- all_facs
    return(c(setNames(list(nested), name), if (identical(expr[[1L]],as.name("/"))) parent))
  }
  if (!is.name(expr)) .unsupported("A computed random grouping variable")
  x <- eval(expr, data, env)
  if (length(x) != nrow(data) || anyNA(x) || !is.atomic(x)) .invalid("Unknown or incomplete grouping variable.")
  f <- factor(x)
  attr(f, "group_columns") <- as.character(expr)
  setNames(list(f), as.character(expr))
}

.group_kernel <- function(group, K, Rscale) {
  if (is.null(K)) return(outer(as.integer(group),as.integer(group),"==") * 1)
  if (isTRUE(attr(group, "ambiguous_dot_labels", exact = TRUE))) {
    .invalid("Distinct nested grouping combinations collide under '.' labels for the group covariance.")
  }
  if (!is.matrix(K) || !is.numeric(K) || any(!is.finite(K)) || nrow(K) != ncol(K) ||
      is.null(rownames(K)) || is.null(colnames(K)) || anyDuplicated(rownames(K)) ||
      anyDuplicated(colnames(K)) || !setequal(rownames(K), colnames(K)) ||
      !all(levels(group) %in% rownames(K))) .invalid("Use matching row and column names for the group covariance.")
  K <- K[, rownames(K), drop = FALSE]
  if (!isSymmetric(K) || any(diag(K) <= 0)) .invalid("Supply a symmetric group covariance with positive diagonal.")
  if (length(Rscale) != 1L || anyNA(Rscale)) .invalid("Supply one scaling convention per known R.")
  if (is.logical(Rscale)) Rscale <- as.integer(Rscale)
  if (is.numeric(Rscale) && Rscale %in% 0:3) Rscale <- c("none","cor","cor0","cov0")[Rscale+1L]
  if (!Rscale %in% c("none","cor","cor0","cov0")) .invalid("Unknown group covariance scaling.")
  # The likelihood in C++ reads doubles.
  storage.mode(K) <- "double"
  if (Rscale %in% c("cor","cor0")) K <- stats::cov2cor(K)
  if (Rscale == "cor0") {
    lower <- min(K)
    if (lower >= 1) .invalid("cor0 needs a correlation below one.")
    K <- (K - lower) / (1 - lower)
  }
  if (Rscale == "cov0") K <- K - min(K)
  ev <- eigen(K,symmetric=TRUE,only.values=TRUE)$values
  if (min(ev) < -max(ev)*length(ev)*1e-12 || any(diag(K)<=0)) .invalid("Invalid scaled random group covariance.")
  unname(K[as.character(group), as.character(group), drop=FALSE])
}

# Resolve the same cell labels at fit and prediction time. CS works on
# observed combinations; a one-axis AR instead preserves every factor level.
.index_values <- function(data, axis) {
  if (!length(axis) || !all(axis %in% names(data))) .invalid("Supply every predictor of the random index.")
  if (length(axis)==1L) return(data[[axis]])
  x <- data[axis]
  if (anyNA(x)) .invalid("Supply complete index values.")
  cells <- interaction(x, drop=TRUE, lex.order=TRUE)
  if (nlevels(cells)!=nrow(unique(x))) .invalid("Use distinct labels for the observed random index cells.")
  cells
}

.index_axes <- function(expr) {
  if (is.symbol(expr)) return(as.character(expr))
  if (!is.call(expr) || length(expr)!=3L || !identical(expr[[1L]], as.name("+"))) {
    .invalid("Use a sum of named columns for a compound-symmetry index.")
  }
  c(.index_axes(expr[[2L]]), .index_axes(expr[[3L]]))
}

.random_wrapper <- function(block) {
  fields <- as.list(block)[-1L]
  opts <- fields[-1L]
  if (!length(fields) || (length(opts) && (is.null(names(opts)) || anyDuplicated(names(opts)) ||
      !all(names(opts) %in% c("name","covariance","hom"))))) {
    .invalid("Specify one random effect and name each wrapper option.")
  }
  label <- opts$name
  if (!is.null(label) && (!is.character(label) || length(label)!=1L || is.na(label) || !nzchar(label))) {
    .invalid("Supply a nonempty random block name.")
  }
  kind <- if (is.null(opts$covariance)) "us" else opts$covariance
  if (!is.character(kind) || length(kind)!=1L || !kind %in% c("id","diag","us","un","cs","hcs","ar","ar1","har","car")) {
    .invalid("Specify a known random covariance type.")
  }
  kind <- switch(kind, un="us", ar1="ar", kind)
  if (!is.null(opts$hom)) {
    if (!kind %in% c("cs","ar")) .invalid("Use 'hom' only with cs or ar1.")
    if (!.flag(opts$hom,"hom")) kind <- paste0("h", kind)
  }
  list(block=fields[[1L]], kind=kind, label=label)
}

.random_syntax <- function(formula) {
  if (!inherits(formula,"formula") || length(formula)!=2L) .invalid("Supply a one-sided random formula.")
  block <- formula[[2L]]
  if (!is.call(block)) .invalid("Specify the coefficients and grouping factor.")
  while (is.call(block) && identical(block[[1L]], as.name("("))) block <- block[[2L]]
  kind <- as.character(block[[1L]])
  label <- NULL
  if (kind %in% c("random","re")) {
    wrapper <- .random_wrapper(block)
    kind <- wrapper$kind
    block <- wrapper$block
    label <- wrapper$label
  } else if (kind %in% c("|","||")) {
    kind <- if (kind == "|") "us" else "diag"
  } else {
    if (length(block)!=2L || !kind %in% c("id","diag","us","un","cs","hcs","ar1","ar","har","car")) {
      .unsupported("This random covariance formula")
    }
    kind <- switch(kind, un="us", ar1="ar", kind)
    block <- block[[2L]]
  }
  if (!is.call(block) || length(block)!=3L || !as.character(block[[1L]]) %in% c("|","||")) {
    .invalid("Expected a random formula of the form ~ coefficient | group.")
  }
  list(kind=kind, expr=block[[2L]], grouping=block[[3L]], label=label)
}

.random_declaration <- function(formula, data, name) {
  parsed <- .random_syntax(formula)
  groups <- .random_groups(parsed$grouping,data,environment(formula))
  groups <- lapply(groups, function(g) {
    attr(g, "group_factors") <- NULL
    g
  })
  if (!is.null(parsed$label)) name <- parsed$label
  if (nzchar(name)) {
    names(groups) <- if (length(groups)==1L) name else paste0(name, "_", names(groups))
  }
  c(parsed, list(groups=groups, name=name))
}

.random_design <- function(block, data, kernel, config, defaults, standardize, coding) {
  expr <- block$expr
  # A local covariance is a complete replacement. An explicit local
  # scalar law can also replace a default scalar law.
  cov <- if (!is.null(config$covariance)) config$covariance else defaults$covariance
  correlation <- config$cor
  if (is.null(correlation)) correlation <- cov$cor
  if (is.null(correlation) && is.null(config$covariance)) correlation <- defaults$cor
  cor_scale <- if (is.null(cov$cor_scale)) "fisher_z" else cov$cor_scale
  if (!is.null(cov$structure) && !identical(cov$structure,block$kind)) {
    .invalid("The prior covariance structure does not match the formula.")
  }
  if (!is.null(config$sd_source)) .unsupported("Custom coefficient scale sources")
  d <- index <- NULL
  if (block$kind %in% c("cs","hcs","ar","har","car")) {
    axes <- .index_axes(expr)
    if (anyDuplicated(axes) || (!block$kind %in% c("cs","hcs") && length(axes)!=1L) ||
        !is.null(config$contrasts)) .invalid("Use distinct index columns and no contrasts in this structure.")
    var <- paste(axes,collapse=":")
    x <- .index_values(data,axes)
    if (!length(x) || anyNA(x)) .invalid("Supply complete index values.")
    levels <- if (is.factor(x)) levels(x) else sort(unique(x))
    if (length(levels)<2L) .invalid("An index correlation requires at least two levels.")
    if (block$kind=="car") {
      index <- suppressWarnings(as.numeric(levels))
      if (any(!is.finite(index)) || anyDuplicated(index)) .invalid("Continuous AR requires distinct numeric distances.")
    }
    Z <- diag(length(levels))[match(as.character(x),as.character(levels)),,drop=FALSE]
    labels <- paste0(var,"[",levels,"]")
  } else {
    f <- stats::as.formula(call("~",expr), env=baseenv())
    axes <- intersect(all.vars(f),names(data)[vapply(data,.categorical,TRUE)])
    base <- setNames(rep("treatment",length(axes)),axes)
    if (is.null(names(coding))) base[] <- coding else {
      shared <- intersect(names(coding),axes)
      base[shared] <- coding[shared]
    }
    local <- config$contrasts
    if (!is.null(local)) {
      if (!is.character(local) || !length(local) || anyNA(local) ||
          (is.null(names(local)) && length(local)!=1L) || anyDuplicated(names(local)) ||
          !all(names(local) %in% axes) || !length(axes)) {
        .invalid("Use one contrast or name a contrast for each selected random factor.")
      }
      if (is.null(names(local))) base[] <- local else base[names(local)] <- local
    }
    coding <- if (length(axes)) base else "treatment"
    d <- bt_design(f, data, scale = standardize, contrast = coding,
                   formula_parsing = if (is.null(block$parsing)) "declared" else block$parsing, random = TRUE)
    Z <- d$matrix
    labels <- d$terms
    for (tm in unique(d$terms)) {
      if (identical(tm, "intercept")) next
      idx_tm <- which(d$terms == tm)
      axes_tm <- strsplit(tm, ":", fixed = TRUE)[[1L]]
      if (length(intersect(axes_tm, names(d$levels)))) {
        tc <- BayesTools::bt_term_cells(d, tm, keep_reference = FALSE)
        if (length(tc$labels) == length(idx_tm)) {
          labels[idx_tm] <- tc$labels
          next
        }
      }
      if (d$coding == "R" && grepl(":", tm, fixed = TRUE)) {
        labels[idx_tm] <- d$raw_column_names[idx_tm]
      }
    }
    labels <- make.unique(labels)
  }
  allocation <- defaults$allocation
  if (!is.null(allocation) && (!inherits(allocation,"bt_allocation") ||
      allocation$target!="sd_component" || !is.null(allocation$parent) || !is.null(allocation$inclusion) ||
      !is.null(allocation$sd_source))) .unsupported("This random allocation")
  units <- .factor_units(d, block$kind)
  leaves <- labels
  for (unit in units) leaves[unit$columns] <- unit$label
  weights <- if (!is.null(allocation$weights)) .allocation_alpha(allocation$weights,unique(leaves))
  BayesTools::bt_covariance(Z,kernel,block$kind,correlation,labels,index,weights,d,cor_scale,allocation,units)
}

# Keep the likelihood keyed by grouping terms while deriving canonical public
# labels from formula-order grouping columns or explicit user names (D6b).
# Legacy positional labels ("component 1", "component_1") remain input aliases.
.component_names <- function(forms) {
  parts <- lapply(seq_along(forms), function(i) {
    form <- forms[[i]]
    keys <- names(form$groups)
    col_labels <- vapply(seq_along(form$groups), function(j) {
      cols <- attr(form$groups[[j]], "group_columns", exact = TRUE)
      if (length(cols)) paste(cols, collapse = ":") else keys[j]
    }, character(1L))
    explicit <- nzchar(form$name)
    display <- if (explicit) {
      if (length(keys) == 1L) form$name else paste0(form$name, ": ", col_labels)
    } else {
      col_labels
    }
    generated <- length(forms) > 1L && !explicit
    legacy_id <- if (generated) {
      id_g <- paste0("component_", i)
      if (length(keys) == 1L) id_g else paste0(id_g, "_", keys)
    } else keys
    legacy_label <- if (generated) {
      lbl_g <- paste("component", i)
      if (length(keys) == 1L) lbl_g else paste0(lbl_g, ": ", keys)
    } else keys
    data.frame(key = keys, id = display, label = display,
               legacy_id = legacy_id, legacy_label = legacy_label,
               owner = i, d6b = TRUE, stringsAsFactors = FALSE)
  })
  if (!length(parts)) return(NULL)
  map <- do.call(rbind, parts)
  aliases <- unique(data.frame(alias = c(map$id, map$label, map$key), key = map$key, stringsAsFactors = FALSE))
  if (anyDuplicated(aliases$alias)) {
    .invalid("Name each random formula explicitly to distinguish its component label.")
  }
  map
}

.mv_plan <- function(random, data, R, Rscale, V, mode, prior, standardize, coding, parsing = "declared") {
  if (!is.character(mode) || length(mode) != 1L || !mode %in% c("auto","marginal","block_mvn","latent","whitened")) .invalid("Unknown known-V parameterization.")
  if (!isSymmetric(unname(V)) || any(!is.finite(V))) .invalid("V must be symmetric and finite.")
  v_diag <- diag(V)
  if (sum(abs(V)) <= sum(abs(v_diag)) * (1 + 1e-13)) {
    ev <- v_diag
  } else {
    ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
  }
  if (min(ev) < -max(ev) * nrow(V) * .Machine$double.eps * 10) .invalid("V must be positive semidefinite.")
  if (!is.null(random) && inherits(random,"formula")) random <- list(random)
  if (!is.null(random) && (!is.list(random) || !length(random))) .invalid("Expected random formulas.")
  aliases <- names(random)
  if (is.null(aliases)) aliases <- rep("", length(random))
  forms <- lapply(seq_along(random), function(i) {
    block <- .random_declaration(random[[i]], data, aliases[i])
    block$parsing <- parsing
    block
  })
  terms <- do.call(c, lapply(forms,function(f) f$groups))
  if (anyDuplicated(names(terms))) .invalid("Each random block requires a distinct group.")
  if (is.matrix(R) && length(terms) == 1L) R <- setNames(list(R), names(terms))
  if (!is.null(R) && (!is.list(R) || is.null(names(R)) || anyDuplicated(names(R)) ||
                      !all(names(R) %in% names(terms)))) .invalid("Name the group covariance by random block.")
  if (!is.null(R) && (length(Rscale) != 1L || !is.null(names(Rscale))) &&
      (!setequal(names(Rscale), names(R)) || anyDuplicated(names(Rscale)))) {
    .invalid("Name each scaling choice by its covariance matrix.")
  }
  blocks <- lapply(names(terms), function(key) {
    scaling <- if (is.null(R[[key]])) FALSE else if (is.null(names(Rscale))) Rscale[[1L]] else Rscale[[key]]
    .group_kernel(terms[[key]], R[[key]], scaling)
  })
  names(blocks) <- names(terms)
  if (!length(blocks) && min(ev) <= 0) .invalid("Without random effects V must be positive definite.")
  settings <- if (inherits(prior,"bt_random")) prior else prior_random()
  if (!all(names(settings$blocks) %in% names(terms))) .invalid("Unknown block in prior_random().")
  controls <- .block_controls(settings, names(terms))
  # An explicit scale binding names a source already owned by a predictor.
  # Keep the declaration separate from covariance priors and resolve it
  # against the final scale layout before building the observation graph.
  sources <- Filter(Negate(is.null), lapply(settings$blocks, function(block) block$sd_source))
  for (key in names(sources)) {
    if (!inherits(sources[[key]], "bt_sd_source")) .invalid("Use random_sd_source for a scale binding.")
    settings$blocks[[key]]["sd_source"] <- list(NULL)
  }
  # Bind an allocation root to a single existing parameter. Its source is
  # validated after the location and scale designs have been resolved.
  allocation_source <- NULL
  nodes <- settings$allocation
  single <- inherits(nodes,"bt_allocation")
  if (single) nodes <- list(nodes)
  for (i in seq_along(nodes)) {
    node <- nodes[[i]]
    if (!is.null(node$terms)) {
      if (!is.character(node$terms) || !is.null(dim(node$terms))) .invalid("Name the terms of an allocation in a character vector.")
      nodes[[i]]$terms <- setNames(as.vector(node$terms), names(node$terms))
    }
    if (is.null(node$sd_source)) next
    if (!inherits(node$sd_source,"bt_sd_source") || !is.null(node$parent) ||
        !is.null(allocation_source) || length(sources) || !is.null(settings$sd) ||
        (length(terms)>1L && node$target!="block")) {
      .invalid("An allocation must have one unambiguous root SD source.")
    }
    allocation_source <- node$sd_source
    nodes[[i]]["sd_source"] <- list(NULL)
  }
  if (length(nodes)) settings$allocation <- if (single) nodes[[1L]] else nodes
  if (length(terms)==1L && length(sources) && sources[[1L]]$shape=="scalar") {
    if (length(nodes)) .invalid("A local coefficient source cannot override an allocation.")
    allocation_source <- sources[[1L]]
    sources <- list()
  }
  has_sd <- function(x) !is.null(x$sd) || !is.null(x$covariance$sd) || length(x$terms) > 0L
  roots <- .allocation_roots(settings, names(terms), has_sd)
  if (!is.null(roots)) {
    if (!is.null(allocation_source)) .invalid("An allocation must have one unambiguous root SD source.")
    settings$allocation <- roots$allocation
    roots <- roots$roots
  }
  complete <- !is.null(roots) || is.null(settings$allocation) && (has_sd(settings) ||
    any(vapply(settings$blocks, has_sd, logical(1))))
  for (key in names(terms)) if (length(settings$blocks[[key]]$terms) && !complete) {
    .invalid("An allocated block already has an SD source. Remove the SD priors of its coefficients or the allocation.")
  }
  component_map <- .component_names(forms)
  component_names <- vapply(seq_along(forms), function(i) {
    f <- forms[[i]]
    if (length(f$groups) == 1L) return(component_map$label[component_map$owner == i])
    if (nzchar(f$name)) return(f$name)
    cols <- attr(f$groups[[1L]], "group_columns", exact = TRUE)
    if (length(cols) > 1L) paste(cols, collapse = "/") else paste("component", i)
  }, "")
  if (anyDuplicated(component_names)) .invalid("Use distinct component names.")
  for (i in seq_along(forms)) {
    check_rows <- if (length(forms[[i]]$groups) > 1L) rep(TRUE, nrow(component_map)) else (component_map$owner != i)
    clash_names <- unique(c(component_map$key[check_rows],
                            component_map$id[check_rows],
                            component_map$label[check_rows]))
    if (component_names[i] %in% clash_names) {
      .invalid(paste0(
        "Random-effect component name '", component_names[i],
        "' collides with a grouping term from another random-effect formula. ",
        "Rename the formula component to a distinct label."
      ))
    }
  }
  components <- component_plan <- owner <- structure <- NULL
  root <- if (inherits(prior,"bt_random")) settings$sd else prior
  if (length(blocks)==1L) {
    config <- settings$blocks[[names(terms)[1L]]]
    if (is.null(config)) config <- random_block()
    covariance <- if (!is.null(config$covariance)) config$covariance else settings$covariance
    if (!complete) {
      allocations <- settings$allocation
      if (inherits(allocations, "bt_allocation")) allocations <- list(allocations)
      if (length(allocations) == 1L) {
        settings$allocation <- allocations[[1L]]
        target <- settings$allocation$terms
        if (!is.null(target) && !identical(unname(target), names(terms))) {
          .invalid("The coefficient allocation must target the fitted random block.")
        }
      }
      for (law in list(config$sd, covariance$sd, settings$allocation$sd)) {
        if (!is.null(law)) {
          if (!is.null(root)) .invalid("Duplicate SD prior.")
          root <- law
        }
      }
    }
    if (!identical(forms[[1L]]$expr,1)) {
      structure <- .random_design(forms[[1L]], data, blocks[[1L]], config, settings, standardize, coding)
    } else if (!is.null(config$cor) || !is.null(settings$cor) || !is.null(config$sd_source) ||
               !is.null(settings$allocation) || !is.null(config$terms) || !is.null(config$covariance$cor) ||
               !is.null(settings$covariance$cor) || !is.null(config$contrasts)) {
      .invalid("An intercept block needs one SD source and no coefficient correlation.")
    }
  } else if (length(blocks) > 1L) {
    extended <- length(blocks) > 2L || !all(vapply(forms, function(f) identical(f$expr, 1), logical(1))) ||
      length(settings$blocks) || !is.null(settings$cor) || !is.null(settings$covariance) ||
      !is.null(settings$allocation)
    if (extended) {
      result <- .kernel_plan(forms, blocks, settings, data, standardize, coding, !is.null(roots))
      if (!is.null(result$root)) root <- result$root
      components <- result$components
      owner <- result$owner
      component_plan <- result$component_plan
    }
  }
  # Model-averaged analyses also accept a list of alternatives.
  alternatives <- is.list(root) && length(root) && all(vapply(root, inherits, NA, "bt_law"))
  if (!is.null(root) && !inherits(root,c("bt_law","bt_gate")) && !alternatives) .invalid("Specify a scalar prior on the SD.")
  c(list(blocks = blocks, terms = terms, controls = controls, mode = mode, structure = structure, root = root,
       stated = inherits(prior, "bt_random") && !is.null(root),
       settings = settings, sources = sources, allocation_source = allocation_source,
       complete = complete, roots = roots, component_names = component_names, component_map = component_map,
       independent = length(forms) > 1L, components = components,
       component_plan = component_plan, owner = owner,
       singular = min(ev) <= max(ev) * nrow(V) * .Machine$double.eps * 10 || any(.sampling_eigen(V)$values == 0)),
    .mv_metadata(forms, terms, data, R, Rscale, structure))
}

.attach_variance <- function(priors, nulls, group, mv, cluster, scale, get_arg, averaged, args) {
  if (!is.null(scale)) {
    if (isTRUE(mv$independent)) .invalid("A common scale is ambiguous for separate random formulas.")
    if (!is.null(nulls$tau) && is.null(mv) && nulls$tau$distribution == "point" &&
        nulls$tau$parameters$location == 0) {
      if (!averaged) .invalid("A scale regression needs a positive heterogeneity intercept.")
      nulls$tau <- NULL
      warning("Spike(0) removed because a scale regression requires a positive SD intercept.", call. = FALSE)
    }
    if (priors$tau$upper <= 0) .invalid("A scale regression needs a positive heterogeneity intercept.")
    priors <- c(priors, scale$priors)
    group <- c(group, scale$group)
    nulls <- c(nulls, scale$nulls)
  }
  if (!is.null(mv) && !length(mv$blocks)) {
    if (!is.null(scale) || any(c("prior_heterogeneity","prior_heterogeneity_null") %in% names(args))) {
      .invalid("Specify a random structure before assigning its heterogeneity.")
    }
    priors$tau <- prior("point", list(0))
    nulls$tau <- NULL
  }
  if (!is.null(cluster) || (length(mv$blocks) == 2L && is.null(mv$component_plan))) {
    rho <- get_arg("prior_heterogeneity_allocation")
    null <- if (averaged) get_arg("prior_heterogeneity_allocation_null")
    if (identical(null, FALSE)) null <- NULL
    if (averaged && "prior_heterogeneity_allocation" %in% names(args) && (is.null(rho) || identical(rho, FALSE))) {
      # Without an alternative, the null is the allocation of every model.
      if (is.null(null)) .invalid("Specify an allocation prior or its null.")
      rho <- null
      null <- NULL
    }
    if (is.null(rho)) rho <- prior("beta", list(1,1))
    if (!averaged) {
      split <- .split_spike(rho)
      rho <- split$law
      null <- split$null
    }
    # Model averaging also takes lists of priors, as for the effect.
    allocation_law <- function(law) {
      if (averaged && is.list(law) && !inherits(law, "bt_law")) law <- .scalar_mixture(law, "rho", 1)
      if (!inherits(law, "bt_law") || law$lower < 0 || law$upper > 1) .invalid("Allocation must lie in [0,1].")
      law
    }
    priors$rho <- allocation_law(rho)
    group <- c(group,"rho")
    nulls$rho <- if (!is.null(null)) allocation_law(null)
  } else if (any(c("prior_heterogeneity_allocation","prior_heterogeneity_allocation_null") %in% names(args))) {
    .invalid("An allocation prior needs a cluster model.")
  }
  if (!is.null(mv$component_plan)) {
    priors <- c(priors, mv$component_plan$laws)
    group <- c(group, names(mv$component_plan$laws))
  }
  if (!is.null(mv$structure)) {
    priors <- c(priors,mv$structure$laws)
    group <- c(group,names(mv$structure$laws))
  }
  list(priors = priors, group = group, nulls = nulls)
}

.latent_plan <- function(family, cluster, counts, midpoint) {
  k <- nrow(counts)
  laws <- list()
  fields <- list()
  add <- function(id, size, law) {
    fields[[id]] <<- length(laws) + seq_len(size)
    laws <<- c(laws, setNames(rep(list(law), size), sprintf("%s[%d]", id, seq_len(size))))
  }
  standard <- prior("normal", list(0,1))
  if (!is.null(cluster)) add("gamma", max(cluster), standard)
  if (family != "normal") {
    add(if (family == "binomial") "pi" else "phi", k, midpoint)
    add("theta", k, standard)
  }
  list(laws = laws, indices = fields)
}

.auxiliary_names <- function(a, key) names(a$latent$laws)[a$latent$indices[[key]]]

.study_scales <- function(a, draws, newdata = NULL) {
  n <- if (is.null(newdata)) length(a$y) else nrow(newdata)
  if (!is.null(a$component_scale)) {
    blocks <- .component_scales(a, draws, newdata)
    return(sqrt(Reduce("+", lapply(blocks, function(v) v^2))))
  }
  tau <- draws[, "tau"]
  if (is.null(a$scale)) return(matrix(tau, nrow(draws), n))
  X <- if (is.null(newdata)) a$scale$matrix else bt_design_at(a$scale, newdata)
  ids <- a$scale$ids[a$scale$terms != "intercept"]
  if (!length(ids)) return(matrix(tau, nrow(draws), n))
  value <- tau * exp(draws[, ids, drop = FALSE] %*% t(X[, ids, drop = FALSE]))
  if (any(!is.finite(value) | value < 0 | (value == 0 & tau > 0))) .invalid("The fitted SD is outside representable range.")
  value
}

.tau_draws <- function(a, newdata = NULL) {
  if (isTRUE(newdata)) return(matrix(rowMeans(.study_scales(a, a$draws)), ncol = 1L))
  .study_scales(a, a$draws, newdata)
}

.sampling_cov <- function(a) if (is.null(a$V)) diag(a$se^2, length(a$se)) else a$V

.latent_cov <- function(a, i) {
  draw <- a$draws[i, , drop = FALSE]
  if (!is.null(a$component_scale)) {
    sd <- .component_scales(a,draw)
    return(.mv_covariance(a,.mv_row_scales(sd,1L),.mv_weights(a,draw)[1L,],seq_along(a$y),sampling=FALSE))
  }
  tau <- as.numeric(.study_scales(a, draw))
  if (a$multilevel) {
    rho <- .between_share(a, draw)
    cross <- outer(a$cluster,a$cluster,"==") * rho
    diag(cross) <- rho + .within_share(a, draw)
  } else if (!is.null(a$V)) {
    return(.mv_covariance(a,tau,.mv_weights(a,draw)[1L,],seq_along(a$y),sampling=FALSE))
  } else return(diag(tau^2, length(tau)))
  tcrossprod(tau) * cross
}

# Allocate the slab first. Separate formulas have independent switches,
# whereas levels in a nested formula share their parent's switch.
.component_switches <- function(mv, variance) {
  null <- variance$nulls$tau
  if (is.null(null) || !isTRUE(mv$independent)) return(list(mv = mv, variance = variance))
  if (null$distribution != "point" || null$lower != 0) .invalid("Component exclusion needs a zero null.")
  owners <- if (is.null(mv$component_plan)) seq_along(mv$blocks) else mv$component_plan$owners
  ids <- paste0("randomGate", seq_len(max(owners)))
  mv$switches <- setNames(ids[owners], names(mv$blocks))
  mv$gate_labels <- setNames(mv$component_names, ids)
  kernel_index <- if (is.null(mv$owner)) seq_along(owners) else mv$owner
  mv$shares <- mv$expr
  mv$expr <- sprintf("(%s) * %s", mv$expr, mv$switches[kernel_index])
  variance$nulls$tau <- NULL
  for (id in ids) {
    variance$priors[[id]] <- prior("point", list(1), prior_weights = variance$priors$tau$weight)
    variance$nulls[[id]] <- null
  }
  variance$group <- c(variance$group, ids)
  list(mv = mv, variance = variance)
}

# Called only on the independent product path selected by .selection_plan.
.selection_sources <- function(mv) {
  grouped <- which(vapply(mv$terms,anyDuplicated,integer(1)) > 0L)
  if (length(grouped)) mv$between <- unname(grouped[[1L]])
  mv$backend <- if (length(grouped)) "conditional" else "independent"
  mv
}

.between_share <- function(a, draws) {
  if (is.null(a$mv$between)) return(draws[, "rho"])
  .mv_weights(a, draws)[, a$mv$between]
}

.within_share <- function(a, draws) {
  if (is.null(a$mv$between)) return(1 - draws[, "rho"])
  if (length(a$mv$blocks) == 1L) return(rep(0, nrow(draws)))
  .mv_weights(a, draws)[, 3L - a$mv$between]
}

.total_sd <- function(a, tau) {
  if (!length(a$mv$switches)) return(tau)
  tau * sqrt(rowSums(.mv_shares(a, a$draws)))
}

.gate_label <- function(mv, key) {
  lbl <- if (key %in% names(mv$gate_labels)) mv$gate_labels[[key]] else
    names(mv$switches)[match(key, mv$switches)]
  if (is.null(lbl) || is.na(lbl)) return(lbl)
  blk_keys <- names(mv$switches)[mv$switches == key]
  if (length(blk_keys)) {
    is_legacy <- grepl("^component [0-9]+$", lbl) || lbl %in% blk_keys
    if (is_legacy) {
      if (length(blk_keys) == 1L) return(.component_labels(mv, blk_keys))
      cols <- mv$prediction_groups[[blk_keys[1L]]]$columns
      if (length(cols) > 1L) return(paste(cols, collapse = "/"))
    }
  }
  lbl
}
