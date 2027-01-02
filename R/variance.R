.nested_group_factor <- function(factors) {
  if (length(factors) == 1L) return(factors[[1L]])
  codes <- lapply(factors, as.integer)
  ord <- do.call(order, codes)
  key <- do.call(paste, c(codes, list(sep = "\x1f")))
  uniq_keys <- unique(key[ord])
  first_rows <- match(uniq_keys, key)
  parts <- unname(lapply(factors, function(f) as.character(f)[first_rows]))
  dot_labels <- do.call(paste, c(parts, list(sep = ".")))
  ambiguous <- anyDuplicated(dot_labels) > 0L
  use_labels <- if (ambiguous) make.unique(dot_labels, sep = "#") else dot_labels
  out <- factor(match(key, uniq_keys), levels = seq_along(uniq_keys), labels = use_labels)
  if (ambiguous) attr(out, "ambiguous_dot_labels") <- TRUE
  attr(out, "level_parts") <- parts
  out
}

# Labels of numbers that do not depend on the display options.
.group_factor <- function(x, name) {
  f <- if (is.double(x) && !is.object(x)) {
    factor(BayesTools::bt_group_text(x), levels = unique(BayesTools::bt_group_text(sort(unique(x)))))
  } else factor(x)
  .check_labels(levels(f), name)
  f
}

# Predictions match the labels by their text, in which "1e+02" is 100.
.check_labels <- function(labels, name) {
  text <- BayesTools::bt_group_text(labels)
  same <- anyDuplicated(text)
  if (same) .invalid(sprintf("Rename the groups \"%s\" and \"%s\" of '%s'. They are the same number.",
                             labels[match(text[same], text)], labels[same], name))
}

# The row of a group covariance for each level of `group`. paste() writes the number 1e5
# as "1e+05". In the names of nested groups, each grouping column can have either form.
.covariance_rows <- function(group, names) {
  parts <- attr(group, "level_parts", exact = TRUE)
  if (is.null(parts)) {
    .check_labels(names, "R")
    return(match(BayesTools::bt_group_text(levels(group)), BayesTools::bt_group_text(names)))
  }
  old <- options(scipen = 0, OutDec = ".")
  on.exit(options(old))
  forms <- lapply(parts, function(x) {
    text <- BayesTools::bt_group_text(x)
    number <- suppressWarnings(as.numeric(text))
    is_number <- !is.na(number) & BayesTools::bt_group_text(number) == text
    list(x, text, ifelse(is_number, as.character(number), text))
  })
  rows <- rep(NA_integer_, nlevels(group))
  choices <- expand.grid(rep(list(1:3), length(parts)))
  for (i in seq_len(nrow(choices))) {
    label <- do.call(paste, c(Map(`[[`, forms, choices[i, ]), list(sep = ".")))
    found <- match(label, names)
    if (any(rows != found, na.rm = TRUE)) .invalid("Two rows of the group covariance name the same group.")
    rows <- ifelse(is.na(rows), found, rows)
  }
  rows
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
  f <- .group_factor(x, as.character(expr))
  attr(f, "group_columns") <- as.character(expr)
  setNames(list(f), as.character(expr))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Known covariance between grouping levels
#'
#' Maps a covariance indexed by group labels to pairs of retained estimates.
#'
#' @section Model and estimand of the group kernel:
#' Given centered group effects with covariance \eqn{G} at unit scale,
#' rows \eqn{i,j} inherit \eqn{H_{ij}=G_{g_i g_j}}. Independent
#' levels have \eqn{G=I}. This is separate from sampling covariance.
#'
#' @section Derivation:
#' 1. Align `K` by names. For `none` use \eqn{G=K}. For `cor` use
#'    \eqn{C=D^{-1}KD^{-1}} with \eqn{D_{gg}=\sqrt{K_{gg}}}.
#' 2. For `cor0` subtract the minimum entry of `C` from every entry
#'    and restore the unit diagonal. For `cov0` subtract the minimum
#'    covariance without dividing. An extended matrix of a prediction keeps the
#'    minimum of the fitted one. With \eqn{J} the matrix of ones,
#' \deqn{G_{\mathrm{cor0}}=\frac{C-\min(C)J}{1-\min(C)},\qquad G_{\mathrm{cov0}}=K-\min(K)J.}
#' 3. After scaling the supplied matrix, index both axes by `group`.
#'    This computes \eqn{H=AGA^\top} for group incidence matrix `A`.
#'
#' @section What must not change:
#' Repeated labels share an effect. Scaling precedes expansion to rows.
#'
#' @section Decisions:
#' 2027-01-01-extended-group-covariance
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.group_kernel <- function(group, K, Rscale, scaled = FALSE) {
  if (is.null(K)) return(outer(as.integer(group),as.integer(group),"==") * 1)
  if (isTRUE(attr(group, "ambiguous_dot_labels", exact = TRUE))) {
    .invalid("Distinct nested grouping combinations collide under '.' labels for the group covariance.")
  }
  # .extend_groups() has checked and scaled its matrix.
  if (!scaled) K <- .check_group_covariance(K)
  rows <- .covariance_rows(group, rownames(K))
  if (anyNA(rows)) .invalid("Use matching row and column names for the group covariance.")
  if (anyDuplicated(rows)) .invalid("Two groups have the same row of the group covariance.")
  if (!scaled) {
    K <- .scale_group_covariance(K, Rscale)
    if (any(diag(K) <= 0)) .invalid("The group covariance needs positive variances after the scaling 'Rscale'.")
    .check_semidefinite(K)
  }
  rows <- rows[as.integer(group)]
  unname(K[rows, rows, drop = FALSE])
}

# Model and estimand in `.group_kernel()`.
.check_group_covariance <- function(K, positive = TRUE) {
  if (!is.matrix(K) || !is.numeric(K) || any(!is.finite(K)) || nrow(K) != ncol(K) ||
      is.null(rownames(K)) || is.null(colnames(K)) || anyDuplicated(rownames(K)) ||
      anyDuplicated(colnames(K)) || anyNA(rownames(K)) || any(rownames(K) == "") || !setequal(rownames(K), colnames(K))) .invalid("Use matching row and column names for the group covariance.")
  K <- K[, rownames(K), drop = FALSE]
  if (!isSymmetric(K) || positive && any(diag(K) <= 0)) .invalid("Supply a symmetric group covariance with positive diagonal.")
  K
}

# Model and estimand in `.group_kernel()`.
.check_semidefinite <- function(K) {
  ev <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -max(ev) * length(ev) * 1e-12) .invalid("The group covariance must be positive semidefinite after the scaling 'Rscale' of the fit.")
}

# `reference` is the matrix of the fit, whose minimum an extended matrix keeps.
# Model and estimand in `.group_kernel()`.
.scale_group_covariance <- function(K, Rscale, reference = K) {
  if (length(Rscale) != 1L || anyNA(Rscale)) .invalid("Supply one scaling convention per known R.")
  if (is.logical(Rscale)) Rscale <- as.integer(Rscale)
  if (is.numeric(Rscale) && Rscale %in% 0:3) Rscale <- c("none","cor","cor0","cov0")[Rscale+1L]
  if (!Rscale %in% c("none","cor","cor0","cov0")) .invalid("Unknown group covariance scaling.")
  # The likelihood in C++ reads doubles.
  storage.mode(K) <- "double"
  if (Rscale %in% c("cor","cor0")) {
    if (any(diag(K) <= 0)) .invalid("A correlation needs positive variances of the groups.")
    K <- stats::cov2cor(K)
    reference <- stats::cov2cor(reference)
  }
  lower <- min(reference)
  if (Rscale == "cor0") {
    if (lower >= 1) .invalid("cor0 needs a correlation below one.")
    K <- (K - lower) / (1 - lower)
  }
  if (Rscale == "cov0") K <- K - lower
  K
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
  stated <- if (is.null(opts$covariance)) "us" else opts$covariance
  kind <- .covariance_kind(stated)
  if (is.null(kind)) .invalid("Specify a known random covariance type.")
  if (!is.null(opts$hom)) {
    if (!kind %in% c("cs","ar")) .invalid("Use 'hom' only with cs or ar1.")
    if (!.flag(opts$hom,"hom")) kind <- paste0("h", kind)
  }
  list(block=fields[[1L]], kind=kind, label=label, wrapper=tolower(stated))
}

# The names of covariance structures in formulas and priors, also those of metafor
.covariance_kind <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) return(NULL)
  x <- tolower(x)
  if (!x %in% c("id", "diag", "us", "un", "cs", "hcs", "ar", "ar1", "har", "car")) return(NULL)
  switch(x, un = "us", ar1 = "ar", x)
}

.random_syntax <- function(formula) {
  if (!inherits(formula,"formula") || length(formula)!=2L) .invalid("Supply a one-sided random formula.")
  block <- formula[[2L]]
  if (!is.call(block)) .invalid("Specify the coefficients and grouping factor.")
  while (is.call(block) && identical(block[[1L]], as.name("("))) block <- block[[2L]]
  kind <- as.character(block[[1L]])
  structure <- kind[1L]
  label <- NULL
  if (kind %in% c("random","re")) {
    wrapper <- .random_wrapper(block)
    kind <- wrapper$kind
    block <- wrapper$block
    label <- wrapper$label
    structure <- wrapper$wrapper
  } else if (kind %in% c("|","||")) {
    kind <- if (kind == "|") "us" else "diag"
  } else {
    kind <- .covariance_kind(kind)
    if (length(block)!=2L || is.null(kind)) .unsupported("This random covariance formula")
    block <- block[[2L]]
  }
  if (!is.call(block) || length(block)!=3L || !as.character(block[[1L]]) %in% c("|","||")) {
    .invalid("Expected a random formula of the form ~ coefficient | group.")
  }
  list(kind=kind, expr=block[[2L]], grouping=block[[3L]], label=label, wrapper=tolower(structure))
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
  c(.level_structure(parsed, data), list(groups=groups, name=name))
}

# un(f | g), id(f | g) and diag(f | g) have one effect for each level of f, as the
# index structures cs() and hcs(). A written 1 or 0 declares coefficients.
# Decision 2027-01-01-formula-parsing-changes-treatment-factors-only
.level_structure <- function(parsed, data) {
  written <- function(expr) {
    if (is.numeric(expr)) return(TRUE)
    is.call(expr) && as.character(expr[[1L]])[1L] %in% c("+", "-", "(") && any(vapply(as.list(expr)[-1L], written, NA))
  }
  if (!parsed$wrapper %in% c("un", "id", "diag") || written(parsed$expr)) return(parsed)
  formula <- stats::as.formula(call("~", parsed$expr), env = baseenv())
  if (!is.name(parsed$expr) && length(attr(stats::terms(formula), "term.labels")) > 1L || !length(.formula_factors(formula, data)) ||
      !identical(.formula_factors(formula, data), deparse1(parsed$expr))) {
    text <- deparse1(parsed$expr)
    .invalid(sprintf(paste0("%s(%s | %s) needs one factor and has %s. Use %s(1 + %s | %s) for an intercept and coefficients",
                            if (!length(.formula_factors(formula, data))) ", or convert a numeric predictor to a factor", "."),
                     parsed$wrapper, text, deparse1(parsed$grouping), if (parsed$wrapper == "id") "a random effect of each level with one common SD" else "one SD for each of its levels",
                     parsed$wrapper, text, deparse1(parsed$grouping)))
  }
  parsed$expr <- call("+", 0, parsed$expr)
  parsed$levels <- TRUE
  parsed
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random coefficient and index designs
#'
#' Constructs the row design used to project a coefficient covariance into observation space.
#'
#' @section Model and estimand of the within-block covariance:
#' At unit block scale, row \eqn{i} contributes \eqn{z_i^\top b_{g_i}}
#' with centered Gaussian coefficients and
#' \eqn{\mathrm{Cov}(b_{g_i},b_{g_j})=H_{ij}DCD}, where `kernel`
#' is \eqn{H}, `D` holds relative SDs and `C` is a correlation matrix.
#' The target is \eqn{H_{ij}z_i^\top DCD z_j}.
#'
#' @section Derivation:
#' 1. For coefficient formulas pass the formula, data, standardization,
#'    parsing mode and resolved contrasts to `BayesTools::bt_design()`.
#'    Use its fitted matrix `Z`. ID has a common SD, diagonal has
#'    separate SDs and US permits unrestricted correlation.
#' 2. For index formulas set `Z` to level indicators. CS and HCS
#'    have common off-diagonal correlation \eqn{\rho} across cells.
#'    AR and HAR use \eqn{\rho^{|j-k|}} in level order. CAR uses
#'    \eqn{\rho^{|x_j-x_k|}} at numeric positions `index`.
#'    HCS and HAR allow distinct SDs.
#' 3. For \eqn{K} heterogeneous SD units sharing a scale, assign share
#'    \eqn{w_j} to unit \eqn{j}. With no explicit split or with
#'    `mean_variance`, \eqn{D_{jj}=\sqrt{K w_j}} keeps the mean variance
#'    at one. With `total_variance` use \eqn{\sqrt{w_j}} so the variances
#'    sum to one. Count the columns of a unit once. Splits across blocks
#'    always allocate total variance.
#' 4. `BayesTools::bt_covariance()` expands the resulting kernel.
#'    For ordinary US blocks the default is LKJ(1). The columns
#'    of a centered factor share an SD and have zero mutual
#'    correlations for each combination of the other predictors. Scalar defaults are uniform
#'    on the admissible raw interval.
#'
#' @section What must not change:
#' Index cells select coefficients directly. A contrast design changes
#' the covariance. A shared factor unit receives just one allocation.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-explicit-sd.R` and `tests/testthat/test-component-scale.R`.
#' @noRd
.random_design <- function(block, data, kernel, config, defaults, standardize, coding) {
  expr <- block$expr
  # A local covariance is a complete replacement. An explicit local
  # scalar law can also replace a default scalar law.
  cov <- if (!is.null(config$covariance)) config$covariance else defaults$covariance
  correlation <- config$cor
  if (is.null(correlation)) correlation <- cov$cor
  if (is.null(correlation) && is.null(config$covariance)) correlation <- defaults$cor
  cor_scale <- if (is.null(cov$cor_scale)) "fisher_z" else cov$cor_scale
  if (!is.null(cov$structure) && !identical(.covariance_kind(cov$structure),block$kind)) {
    .invalid("The prior covariance structure does not match the formula.")
  }
  if (!is.null(config$sd_source)) .unsupported("Custom coefficient scale sources")
  d <- index <- NULL
  if (block$kind %in% c("cs","hcs","ar","har","car")) {
    axes <- .index_axes(expr)
    if (anyDuplicated(axes) || (!block$kind %in% c("cs","hcs") && length(axes)!=1L) ||
        !is.null(config$contrasts)) .invalid("Use distinct index columns and no contrasts in this structure.")
    x <- .index_values(data,axes)
    if (!length(x) || anyNA(x)) .invalid("Supply complete index values.")
    levels <- if (is.factor(x)) levels(x) else sort(unique(x))
    if (length(levels)<2L) .invalid("An index correlation requires at least two levels.")
    if (block$kind=="car") {
      index <- suppressWarnings(as.numeric(levels))
      if (any(!is.finite(index)) || anyDuplicated(index)) .invalid("Continuous AR requires distinct numeric distances.")
    }
    Z <- diag(length(levels))[match(as.character(x),as.character(levels)),,drop=FALSE]
    first <- match(as.character(levels),as.character(x))
    values <- unlist(lapply(axes,function(axis) if (length(axes)==1L) as.character(levels) else as.character(data[[axis]][first])))
    labels <- BayesTools::bt_format_cell(data.frame(row=rep(seq_along(levels),length(axes)),axis=rep(seq_along(axes),each=length(levels)),
                                                    predictor=rep(axes,each=length(levels)),role="level",level=values))
  } else {
    f <- stats::as.formula(call("~",expr), env=baseenv())
    axes <- .formula_factors(f, data)
    local <- config$contrasts
    if (!is.null(local)) {
      if (isTRUE(block$levels)) .invalid("This structure has one SD for each level and no contrasts.")
      if (!is.character(local) || !length(local) || anyNA(local) ||
          (is.null(names(local)) && length(local)!=1L) || anyDuplicated(names(local)) ||
          !all(names(local) %in% axes) || !length(axes)) {
        .invalid("Use one contrast or name a contrast for each selected random factor.")
      }
      if (is.null(names(local))) local <- setNames(rep(local, length(axes)), axes)
    }
    # A contrast of the block, of the location formula, or else of the setting
    contrast <- if (isTRUE(block$levels)) setNames("independent", axes) else {
      stated <- c(local, coding$location[setdiff(names(coding$location), names(local))])
      own <- intersect(axes, names(stated))
      c(stated[own], .factor_contrasts(f, data, coding$setting, axes = setdiff(axes, own)))
    }
    d <- bt_design(f, data, scale = standardize, contrast = if (length(contrast)) contrast else "treatment",
                   formula_parsing = if (is.null(block$parsing)) "declared" else block$parsing, random = TRUE)
    Z <- d$matrix
    labels <- BayesTools::bt_coefficients(d, "raw")$labels
  }
  allocation <- defaults$allocation
  if (!is.null(allocation) && (!inherits(allocation,"bt_allocation") ||
      allocation$target!="sd_component" || !is.null(allocation$parent) || !is.null(allocation$inclusion) ||
      !is.null(allocation$sd_source))) .unsupported("This random allocation")
  units <- if (!is.null(d) && block$kind %in% c("diag", "us")) BayesTools::bt_random_units(d) else list()
  leaves <- labels
  for (unit in units) leaves[unit$columns] <- unit$label
  weights <- if (!is.null(allocation$weights)) .allocation_alpha(allocation$weights,unique(leaves))
  plan <- BayesTools::bt_covariance(Z,kernel,block$kind,correlation,labels,index,weights,d,cor_scale,allocation,units)
  if (is.null(d)) return(plan)
  fields <- as.list.environment(plan, all.names=TRUE)
  fields$original <- .original_record(d, data, "The random effects leave out")
  bt_record("bt_covariance", fields)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random covariance with known sampling error
#'
#' Assigns each random block a design, a group covariance and a source of scale.
#'
#' @section Model and estimand of the multivariate variance plan:
#' Before selection, \eqn{y=X\beta+a+u+e} with independent
#' \eqn{e\sim N(0,V)} and \eqn{u\sim N(0,T)}. Given the branch,
#' `.multivariate_graph()` adds the offset
#' \deqn{a_i=s(1-E_i)(\mathrm{PET}\,\mathrm{se}_i+\mathrm{PEESE}\,\mathrm{se}_i^2),}
#' where \eqn{s} is the effect direction, \eqn{E_i} indicates exemption
#' and inactive slopes are zero. The covariance is unchanged. For independent
#' blocks with row SDs \eqn{d_{ib}} and unit kernels \eqn{H_b},
#' \deqn{M_{ij}=V_{ij}+T_{ij}=V_{ij}+\sum_b d_{ib}d_{jb}H_{b,ij}.}
#' The plan specifies the kernels and ownership of the scales.
#'
#' @section Derivation:
#' 1. `.random_groups()` expands nesting into child combinations and
#'    parent groups for a slash, or only combinations for a colon.
#'    Use `.group_kernel()` for each. No random formula means
#'    \eqn{T=0}, requiring positive definite `V`.
#' 2. A single intercept uses its group kernel directly. For slopes
#'    or indices `.random_design()` also applies the coefficient
#'    covariance. Two ordinary intercepts use weights \eqn{1-\rho,\rho}
#'    in block order. `.kernel_plan()` handles more general sums.
#' 3. `.allocation_roots()` separates disjoint root SDs. An allocation
#'    inherits one source. A complete unallocated declaration draws
#'    separate SDs even when blocks inherit the same law. A shared
#'    scalar source reuses its coefficient, and a row source reuses
#'    its scale predictor.
#'
#' @section What must not change:
#' A choice of `mode` changes representation only. Singularity of `V`
#' requires checking the sum with the declared random effects in
#' `.check_redundant()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-component-scale.R` and `tests/testthat/test-redundant-estimates.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Priors of a shared scale and variance fraction
#'
#' Combines the SD, scale predictors and allocation laws for a common scale.
#'
#' @section Model and estimand of the two-component allocation:
#' For total SD \eqn{t}, the two variance scales are
#' \eqn{t^2(1-\rho)} and \eqn{t^2\rho}. The default share is
#' \eqn{\rho\sim\mathrm{Beta}(1,1)} without a null. For clusters
#' the second component is between clusters.
#'
#' @section Derivation:
#' 1. Attach the slope laws to the SD intercept. Under averaging the
#'    intercept keeps its null of zero heterogeneity, in which the slopes have no effect. An intercept
#'    stated in `prior_scale` is the whole prior and has only the nulls that it states.
#'    A known covariance with no random block fixes `tau` at zero.
#' 2. Attach the share `rho` for clusters or the simple two-block
#'    plan. `.split_spike()` separates a single-model spike and
#'    `.scalar_mixture()` combines averaged alternatives at unit
#'    multiplier. A sole null becomes the law of every model.
#' 3. Append the laws of declared component and coefficient splits.
#'    Their own weights replace the simple allocation where applicable.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-model-resolution.R` and `tests/testthat/test-jeffreys.R`.
#' @noRd
.attach_variance <- function(priors, nulls, group, mv, cluster, scale, get_arg, averaged, args) {
  if (!is.null(scale)) {
    if (isTRUE(mv$independent)) .invalid("A common scale is ambiguous for separate random formulas.")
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Independent coordinates of latent effects
#'
#' Records the prior and index of each auxiliary variable used by `.compile()`.
#'
#' @section Model and estimand of auxiliary priors:
#' For each cluster use \eqn{\gamma_g\sim N(0,1)}. For paired counts
#' also use independent \eqn{\theta_i\sim N(0,1)} and one shared arm
#' midpoint per study. The contrast is
#' \deqn{\delta_i=\mu_i+t_i(\sqrt{\rho}\gamma_{g_i}+\sqrt{1-\rho}\theta_i),}
#' with \eqn{\rho=0} and the cluster term omitted without clusters.
#'
#' @section Derivation:
#' 1. `add` gives each independent coordinate a separate index and law.
#'    For ordinary Gaussian rows the within deviation integrates into
#'    the row variance in `.compile()`.
#' 2. `.midpoint()` supplies `pi` on the probability scale (uniform
#'    by default) or `phi` on the log-rate scale (normal centered at
#'    the pooled log rate with default SD one). The arm predictors
#'    add and subtract \eqn{\delta_i/2} around the logit or log rate.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-target-kernels.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Heterogeneity SD by row
#'
#' @section Model and estimand of the row scale:
#' For each draw, the SD at zero predictors is \eqn{t}. With fitted
#' nonintercept scale row \eqn{z_i}, the root SD is
#' \eqn{t_i=t\exp(z_i^\top b)}. For separate block scales return
#' \eqn{\sqrt{\sum_k s_{ik}^2}} using the SDs of `.component_scales()`.
#'
#' @section Derivation:
#' Select slope `ids`, obtain `X` from the fit or pass the design and
#' prediction frame to `BayesTools::bt_design_at()`, then multiply
#' `tau` by the exponential of the slope product. No slopes gives `tau`.
#'
#' @section What must not change:
#' Slopes act on log SD. This scale precedes the row projection through
#' random slopes or a known group covariance.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R` and `tests/testthat/test-component-scale.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Mean of the row scales
#'
#' @section Model and estimand of the mean row SD:
#' For `newdata = TRUE` the target in each draw is
#' \eqn{n^{-1}\sum_i t_i} over the fitted rows, otherwise the individual SDs.
#'
#' @section Derivation:
#' Take row means of the draw by row matrix from `.study_scales()`
#' after the exponential and any variance addition. For multivariate
#' prediction, `.pooled_scale()` averages each block's SD and design
#' columns before combining the block variances.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.tau_draws <- function(a, newdata = NULL) {
  if (isTRUE(newdata)) return(matrix(rowMeans(.study_scales(a, a$draws)), ncol = 1L))
  .study_scales(a, a$draws, newdata)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Sampling covariance of the retained estimates
#'
#' @section Model and estimand of the sampling covariance:
#' The sampling error has \eqn{e\sim N(0,V)} before selection.
#'
#' @section Derivation:
#' Return the retained `V` or, for independent errors, square the
#' standard errors to obtain \eqn{V=\mathrm{diag}(\mathrm{se}_i^2)}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.sampling_cov <- function(a) if (is.null(a$V)) diag(a$se^2, length(a$se)) else a$V

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random-effect covariance before observing the estimates
#'
#' Returns the covariance of latent deviations at one draw of the model parameters.
#'
#' @section Model and estimand of the latent row covariance:
#' Conditional on parameter draw `i`, integrate the Gaussian deviations
#' in the underlying model. With independent standard normals shared
#' by cluster and unique to each row,
#' \deqn{u_j=t_j(\sqrt{b}\gamma_{g_j}+\sqrt{w}\theta_j),\qquad T_{jk}=t_jt_k(b\,1_{\{g_j=g_k\}}+w\,1_{\{j=k\}}).}
#'
#' @section Derivation:
#' 1. Independence removes the mixed products. `.between_share()`
#'    and `.within_share()` supply \eqn{b,w}. Set the diagonal of
#'    `cross` to their sum and multiply by the outer product of
#'    `tau`. With no dependence use \eqn{\mathrm{diag}(t_j^2)}.
#' 2. For a general multivariate plan pass the root or component SDs
#'    and `.mv_weights()` to `.mv_covariance()` with sampling disabled
#'    to obtain the random part of `.mv_plan()`.
#'
#' @section What must not change:
#' Exclude `.sampling_cov()` and preserve zero shares. A closed gate
#' can make \eqn{b+w<1}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Formula inclusion in an averaged model
#'
#' @section Model and estimand of the formula switches:
#' For a common slab SD \eqn{t} and zero null, independent formulas
#' have independent prior switches \eqn{I_f} with inclusion probability
#' \eqn{a/(a+b)} for slab and null weights \eqn{a,b}. Block \eqn{j}
#' receives \eqn{t^2m_j I_{f(j)}} after the slab allocation \eqn{m_j}.
#'
#' @section Derivation:
#' Replace the common null with a point at one versus zero per formula,
#' map each kernel to its block and formula via `owner` and `owners`,
#' and multiply `expr` by that switch, retaining the original `shares`.
#'
#' @section What must not change:
#' Nested groups of one formula share their switch. Surviving blocks
#' retain their original amounts.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Between and within variance multipliers
#'
#' @section Model and estimand of the cluster multipliers:
#' For ordinary clusters the between and within multipliers are
#' \eqn{b=\rho} and \eqn{w=1-\rho}. In the independent product selection
#' path use the realized repeated-group and singleton contributions.
#'
#' @section Derivation:
#' `.selection_sources()` identifies the repeated grouping by duplicated
#' levels. Read its column from `.mv_weights()` and in `.within_share()`
#' read the other column, or return zero if there is no other block.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
.between_share <- function(a, draws) {
  if (is.null(a$mv$between)) return(draws[, "rho"])
  .mv_weights(a, draws)[, a$mv$between]
}

.within_share <- function(a, draws) {
  if (is.null(a$mv$between)) return(1 - draws[, "rho"])
  if (length(a$mv$blocks) == 1L) return(rep(0, nrow(draws)))
  .mv_weights(a, draws)[, 3L - a$mv$between]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Realized aggregate SD
#'
#' @section Model and estimand of the gated total:
#' Given slab SD \eqn{t} and realized block multipliers \eqn{m_j},
#' the variance-additive SD is \eqn{t\sqrt{\sum_j m_j}}.
#'
#' @section Derivation:
#' With switches sum the columns of `.mv_shares()` before taking the
#' square root, otherwise keep the original `tau`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths-declared-priors.R`.
#' @noRd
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
