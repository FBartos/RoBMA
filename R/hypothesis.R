.level_selector <- function(name, level, labels, aliases = NULL, cells = NULL, raw_selector = NULL) {
  if (!is.null(raw_selector) && raw_selector %in% labels) return(raw_selector)
  if (!is.null(cells) && is.data.frame(cells) && nrow(cells)) {
    cand <- if (!is.null(raw_selector) && nzchar(raw_selector)) raw_selector else paste0(name, "[", level, "]")
    idx <- tryCatch(
      BayesTools::bt_resolve_cell(cand, cells, aliases = TRUE),
      BayesTools_cell_error = function(e) .invalid(conditionMessage(e))
    )
    if (!is.na(idx) && idx >= 1L && idx <= length(labels)) return(labels[idx])
    .invalid(paste("Unknown or ambiguous level", cand))
  }
  parts <- trimws(strsplit(level, ",", fixed = TRUE)[[1L]])
  if (length(parts) > 1L && all(grepl("=", parts, fixed = TRUE))) {
    keys <- trimws(sub("=.*$", "", parts))
    axes <- strsplit(name, ":", fixed = TRUE)[[1L]]
    if (anyDuplicated(keys) || !all(keys %in% axes)) .invalid("Use one selector for each requested factor.")
    values <- trimws(sub("^[^=]*=", "", parts))
    level <- paste(values[match(intersect(axes, keys), keys)], collapse = ",")
  }
  selected <- paste0(name, "[", level, "]")
  hit <- which(labels == selected)
  if (!length(hit) && length(aliases) == length(labels)) {
    hit <- which(aliases == selected)
  }
  if (length(hit) != 1L) .invalid(paste("Unknown or ambiguous level", if (!is.null(raw_selector)) raw_selector else selected))
  labels[hit]
}

.split_component_scale_prefix <- function(a, label) {
  if (is.null(a$component_scale) || isTRUE(a$component_scale$explicit) || !length(a$component_scale$roots)) {
    return(NULL)
  }
  for (root in a$component_scale$roots) {
    suffix <- sub("^tau_", "", root$id)
    pub_lbl <- .scale_root_label(a, root)
    lbl_variants <- unique(c(as.character(root$label), pub_lbl))
    prefixes <- unique(c(
      paste0("log_", root$id, "_"),
      root$prefix,
      paste0("(log_", root$id, ") "),
      paste0(lbl_variants, ": "),
      paste0(suffix, ":")
    ))
    prefixes <- prefixes[order(nchar(prefixes), decreasing = TRUE)]
    for (pref in prefixes) {
      # study:f[b] is a cell of the interaction if the moderators have one
      if (startsWith(label, pref) && !(pref == paste0(suffix, ":") && gsub("\\[[^]]*\\]", "", label) %in% a$design$terms)) {
        rest <- trimws(substring(label, nchar(pref) + 1L))
        if (nzchar(rest)) return(list(root = root, rest = rest, prefix = pref))
      }
    }
  }
  NULL
}

# The coefficients by the names that the tables print, such as
# poly(x, 2)1:f[b], or x[0SD] for the marginal means of log(x).
.printed_coefficients <- function(a, object = NULL, scales = TRUE) {
  if (inherits(object, "marginal_means.brma")) {
    return(.printed_rows(object$terms, function(term) if (is.null(object$levels)) .grid(a, term)$labels else object$levels, all = TRUE))
  }
  roots <- if (scales) unname(Filter(function(root) !length(root$axis_ids), a$component_scale$roots))
  c(.printed_terms(a$design), if (scales && !is.null(a$scale)) .printed_terms(a$scale),
    unlist(lapply(roots, function(root) {
      c(.printed_terms(root$design, root$prefix), .printed_terms(root$design, root$prefix, paste0(.scale_root_label(a, root), ": ")))
    }), recursive = FALSE))
}

.printed_target <- function(object, term, label, standardized, component) {
  target <- .target(object, term, standardized, component = component, keep_reference = TRUE)
  target$weights <- .contrast_row(target$weights, label)
  target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
  target$offset <- 0
  target
}

.printed_terms <- function(d, prefix = "", shown = prefix) {
  .printed_rows(unique(d$terms), function(term) {
    cells <- .term_cells(d, term, keep_reference = TRUE)
    if (is.null(cells)) term else cells$labels
  }, prefix, shown)
}

.printed_rows <- function(terms, labels, prefix = "", shown = prefix, all = FALSE) {
  unlist(lapply(setdiff(terms, if (!all) "intercept"), function(term) {
    own <- labels(term)
    setNames(lapply(own, function(label) list(term = paste0(prefix, term), label = label)), paste0(shown, own))
  }), recursive = FALSE)
}

.cluster_names <- c("tau [within]", "tau [between]", "tau2 [within]", "tau2 [between]")

# The names that a hypothesis can contain, also as coef() writes them, such as
# (mu) x and (log_tau) study: x, and as the tables of a single scale do.
.statement_names <- function(object) {
  if (inherits(object, "scalar_posterior")) return(NULL)
  a <- .analysis(object)
  printed <- names(.printed_coefficients(a, object))
  if (inherits(object, "marginal_means.brma")) return(printed)
  within <- unlist(lapply(a$component_scale$roots, function(root) if (!length(root$axis_ids)) names(.printed_terms(root$design))))
  c(printed, within, "(log_tau) exp(intercept)", .cluster_names,
    outer(c("(mu) ", "(log_tau) ", "scale:", "mu_", "log_tau_"), printed, paste0))
}

# scale:poly(x, 2)1 and mu_poly(x, 2)1 are coefficients of a term, unless the
# model gives the name another meaning: mu_f[b] can be a level of a factor mu_f.
.operand <- function(object, label, standardized, component) {
  tryCatch(.declared_operand(object, label, standardized, component), RoBMA_input_error = function(e) {
    if (inherits(object, c("marginal_means.brma", "scalar_posterior"))) stop(e)
    a <- .inference_context(object)
    label <- sub("^\\(log_tau\\) ", "scale:", label)
    prefix <- regmatches(label, regexpr("^(scale:|log_tau_|mu_)", label))
    if (!length(prefix)) stop(e)
    own <- if (prefix == "mu_") "mods" else "scale"
    bare <- substring(label, nchar(prefix) + 1L)
    row <- .printed_terms(if (own == "mods") a$design else a$scale)[[bare]]
    # f[b] is no such coefficient, and mu_f[b] with an unknown level b stays an error
    if (is.null(row) || gsub('\\[("([^"\\\\]|\\\\.)*"|[^]"])*\\]', "", bare) == row$term || !component %in% c("auto", own, if (own == "mods") "location")) stop(e)
    .printed_target(object, paste0(if (own == "scale") "scale:", row$term), row$label, standardized, own)
  })
}

.declared_operand <- function(object, label, standardized, component) {
  a <- .inference_context(object)
  if (inherits(object, "scalar_posterior")) {
    if (!identical(label, a$parameter)) .invalid("The named parameter does not match the scalar posterior.")
    branch <- .scalar_case(label, a$law, rep(TRUE, nrow(a$draws)), 1)
    return(list(weights = setNames(1, label), gate = label, term = label, component = "draws",
                cases = list(branch), power = 1L, offset = 0))
  }
  if (startsWith(label, "(mu) ") && !grepl(": (tau|rho)", label)) {
    if (!component %in% c("auto", "location", "mods")) .invalid("A location label needs the location component.")
    label <- sub("^\\(mu\\) ", "", label)
    component <- "mods"
  } else if (startsWith(label, "(log_tau) ")) {
    if (!component %in% c("auto", "scale")) .invalid("A scale label needs the scale component.")
    rest_lt <- sub("^\\(log_tau\\) ", "", label)
    label <- if (rest_lt == "exp(intercept)" || !is.null(.split_component_scale_prefix(a, rest_lt))) rest_lt else paste0("scale:", rest_lt)
    component <- "scale"
  }
  if (!inherits(object, "marginal_means.brma")) {
    label <- .scale_name(a, label, component)
    if (grepl("^(omega|bias)($|\\[)", label) && !label %in% c(a$design$terms, a$scale$terms)) {
      .invalid("Selection weights and the type of publication bias cannot be tested. See summary() for their estimates and inclusion.")
    }
    if (component == "auto" && label %in% a$design$terms &&
        (!is.null(.random_id(a, label)) || (label == "rho" && .has_random_rho(a)) || label %in% .scalar_catalog(a))) {
      stop(errorCondition(paste0("Ambiguous term '", label, "'. Specify component = 'mods' or component = 'random'."),
                          call = NULL, class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
    }
    scalar <- .scalar_target(a, label, standardized, component)
    if (!is.null(scalar)) return(scalar)
  }
  id <- .random_id(a, label)
  if (!is.null(id)) {
    target <- .target(object, label, standardized, component = component)
    target$weights <- .contrast_row(target$weights, 1L)
    target$offset <- 0
    return(target)
  }
  if (grepl("\\{[1-9][0-9]*\\}$", label) && !inherits(object, "marginal_means.brma")) {
    name <- sub("\\{.*$", "", label)
    target <- .target(object, name, standardized, component = component)
    design <- if (!is.null(target$design)) target$design else if (target$component == "scale") a$scale else a$design
    rows <- which(design$terms == target$term)
    position <- as.numeric(sub("^.*\\{([0-9]+)\\}$", "\\1", label))
    if (position > length(rows)) .invalid("Contrast coordinate is outside the declared term.")
    index <- rows[position]
    basis <- if (standardized) {
      m <- diag(length(design$ids))
      dimnames(m) <- list(design$ids, design$ids)
      m
    } else .original_basis(design)
    target$weights <- .contrast_row(basis, index)[colnames(target$weights)]
    target$offset <- 0
    return(target)
  }
  printed <- .printed_coefficients(a, object)
  if (label %in% names(printed) && !label %in% c(a$design$terms, a$scale$terms)) {
    return(.printed_target(object, printed[[label]]$term, printed[[label]]$label, standardized, component))
  }
  level <- FALSE
  level_name <- NULL
  raw_sel <- NULL
  name <- label
  if (grepl("[", label, fixed = TRUE)) {
    cs_split <- if (!inherits(object, "marginal_means.brma") && component %in% c("auto", "scale", "random")) {
      .split_component_scale_prefix(a, label)
    } else NULL
    if (!is.null(cs_split)) {
      root <- cs_split$root
      body_lbl <- cs_split$rest
      parsed_cell <- tryCatch(BayesTools::bt_parse_cell(body_lbl), BayesTools_cell_error = function(e) NULL)
      if (!is.null(parsed_cell) && any(vapply(parsed_cell$axes, `[[`, logical(1L), "has_value"))) {
        clean_axes <- vapply(parsed_cell$axes, `[[`, character(1L), "predictor")
        all_terms <- unique(root$design$terms)
        term_cand <- paste(clean_axes, collapse = ":")
        if (!term_cand %in% all_terms && length(clean_axes) > 1L) {
          hits_t <- all_terms[vapply(strsplit(all_terms, ":", fixed = TRUE),
                                     function(ax) length(ax) == length(clean_axes) && setequal(ax, clean_axes),
                                     logical(1L))]
          if (length(hits_t) == 1L) term_cand <- hits_t
        }
        name <- paste0(root$prefix, term_cand)
        raw_sel <- body_lbl
        level <- TRUE
        if (!is.null(parsed_cell$legacy)) {
          level_name <- parsed_cell$legacy$raw_inner
        } else {
          has_sel <- vapply(parsed_cell$axes, `[[`, logical(1L), "has_value")
          sel_vals <- vapply(parsed_cell$axes[has_sel], function(ax) as.character(ax$value), character(1L))
          sel_axes <- clean_axes[has_sel]
          level_name <- if (length(sel_axes) > 1L) paste(paste0(sel_axes, "=", sel_vals), collapse = ",") else sel_vals
        }
      }
    } else {
      has_sc_pref <- startsWith(label, "scale:")
      body_lbl <- if (has_sc_pref) substring(label, 7L) else label
      parsed_cell <- tryCatch(BayesTools::bt_parse_cell(body_lbl), BayesTools_cell_error = function(e) NULL)
      if (!is.null(parsed_cell) && any(vapply(parsed_cell$axes, `[[`, logical(1L), "has_value"))) {
        axes <- vapply(parsed_cell$axes, `[[`, character(1L), "predictor")
        clean_axes <- axes
        pref_mod <- ""
        all_terms <- unique(c(a$design$terms, if (!is.null(a$scale)) a$scale$terms))
        matches_any_term <- function(cand_ax) {
          tc <- paste(cand_ax, collapse = ":")
          if (tc %in% all_terms) return(TRUE)
          if (length(cand_ax) > 1L) {
            return(any(vapply(strsplit(all_terms, ":", fixed = TRUE),
                              function(ax) length(ax) == length(cand_ax) && setequal(ax, cand_ax),
                              logical(1L))))
          }
          FALSE
        }
        if (!has_sc_pref && !matches_any_term(axes)) {
          if (startsWith(axes[1L], "log_tau_")) {
            cand1 <- c(substring(axes[1L], 9L), axes[-1L])
            if (matches_any_term(cand1)) {
              pref_mod <- "log_tau_"
              clean_axes <- cand1
            }
          } else if (startsWith(axes[1L], "mu_")) {
            cand1 <- c(substring(axes[1L], 4L), axes[-1L])
            if (matches_any_term(cand1)) {
              pref_mod <- "mu_"
              clean_axes <- cand1
            }
          }
        }
        term_cand <- paste(clean_axes, collapse = ":")
        if (!term_cand %in% all_terms && length(clean_axes) > 1L) {
          hits_t <- all_terms[vapply(strsplit(all_terms, ":", fixed = TRUE),
                                     function(ax) length(ax) == length(clean_axes) && setequal(ax, clean_axes),
                                     logical(1L))]
          if (length(hits_t) == 1L) term_cand <- hits_t
        }
        name <- paste0(if (has_sc_pref) "scale:" else pref_mod, term_cand)
        raw_sel <- if (nzchar(pref_mod)) substring(body_lbl, nchar(pref_mod) + 1L) else body_lbl
        level <- TRUE
        if (!is.null(parsed_cell$legacy)) {
          level_name <- parsed_cell$legacy$raw_inner
        } else {
          has_sel <- vapply(parsed_cell$axes, `[[`, logical(1L), "has_value")
          sel_vals <- vapply(parsed_cell$axes[has_sel], function(ax) as.character(ax$value), character(1L))
          sel_axes <- clean_axes[has_sel]
          level_name <- if (length(sel_axes) > 1L) paste(paste0(sel_axes, "=", sel_vals), collapse = ",") else sel_vals
        }
      }
    }
  }
  target <- .target(object, name, standardized, component = component, keep_reference = level)
  map <- target$weights
  if (level) {
    matcher <- .level_selector(target$term, level_name, rownames(map), target$aliases,
                               cells = target$cells, raw_selector = raw_sel)
    target$weights <- .contrast_row(map, matcher)
  } else {
    if (nrow(map) != 1L) .invalid("Use a named factor level.")
    target$weights <- .contrast_row(map, 1L)
  }
  target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
  target$offset <- 0
  target
}

# Accumulate the coefficient vector separately for each reported term.
# Centering can make an interaction contribute to a slope without making
# the interaction's gate part of the hypothesis on that slope.
.affine_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$parts <- lapply(x$parts, function(w) w * multiple)
  if (!is.null(x$declared_base)) {
    if (multiple == 0) {
      x$declared_base <- numeric(0)
      x$declared_scale <- 1
    } else {
      x$declared_scale <- x$declared_scale * multiple
    }
  }
  x$offset <- x$offset * multiple
  x
}

# Drop only arithmetic cancellation at the precision of the operands.
# An isolated small coefficient remains a contributor on its own scale.
.add_coordinates <- function(x, y) {
  z <- x + y
  cancel <- sign(x) != sign(y) & abs(z) <= 4 * .Machine$double.eps * pmax(abs(x), abs(y))
  z[cancel] <- 0
  z
}

.affine_sum <- function(a, b) {
  if (!length(a$weights)) {
    b$offset <- b$offset + a$offset
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- a$offset + b$offset
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("These targets use different coordinate systems.")
  a$offset <- a$offset + b$offset
  if (!is.null(a$declared_base) && !is.null(b$declared_base)) {
    if (!length(a$declared_base)) {
      a$declared_base <- b$declared_base
      a$declared_scale <- b$declared_scale
    } else if (length(b$declared_base)) {
      if (identical(a$declared_base, b$declared_base)) {
        sc_sum <- a$declared_scale + b$declared_scale
        if (abs(sc_sum) <= 4 * .Machine$double.eps * max(abs(a$declared_scale), abs(b$declared_scale))) {
          a$declared_base <- numeric(0)
          a$declared_scale <- 1
        } else {
          a$declared_scale <- sc_sum
        }
      } else {
        keys <- union(names(a$declared_base), names(b$declared_base))
        va <- setNames(numeric(length(keys)), keys)
        va[names(a$declared_base)] <- a$declared_base * a$declared_scale
        vb <- setNames(numeric(length(keys)), keys)
        vb[names(b$declared_base)] <- b$declared_base * b$declared_scale
        decl <- .add_coordinates(va, vb)
        decl <- decl[decl != 0]
        a$declared_base <- if (length(decl)) decl[order(names(decl))] else numeric(0)
        a$declared_scale <- 1
      }
    }
  } else {
    a$declared_base <- NULL
    a$declared_scale <- NULL
  }
  if (!length(a$parts) || !length(b$parts)) {
    # Marginal levels use inclusion of the final projected coefficients.
    a$dynamic <- c(a$dynamic, b$dynamic)
    a$weights <- .add_coordinates(a$weights, b$weights)
    return(a)
  }
  for (key in names(b$parts)) {
    old <- a$parts[[key]]
    a$parts[[key]] <- if (is.null(old)) b$parts[[key]] else .add_coordinates(old, b$parts[[key]])
  }
  a$weights <- Reduce(.add_coordinates, a$parts)
  used <- names(a$parts)[vapply(a$parts, function(w) any(w != 0), logical(1))]
  a$gate <- if (length(used) == 1L) used else NULL
  a
}

# Parse the expression but never evaluate it in R. Only affine arithmetic
# and literal scalar references can become target coordinates.
.affine <- function(text, object, standardized, component) {
  label <- function(name) {
    item <- .operand(object, name, standardized, component)
    if (!is.null(item$gate)) item$parts <- setNames(list(item$weights), item$gate)
    leaf_id <- paste(
      if (is.null(item$component)) "" else item$component,
      paste(names(item$weights), sprintf("%.17g", unname(item$weights)), sep = "=", collapse = ","),
      if (!is.null(item$cases)) paste0("scalar:", item$term) else "",
      sep = "|"
    )
    item$declared_base <- setNames(1, leaf_id)
    item$declared_scale <- 1
    item
  }
  text <- trimws(text)
  context <- .inference_context(object)
  if (!inherits(object, c("scalar_posterior", "marginal_means.brma"))) text <- .scale_name(context, text, component)
  if (!is.null(context$component_scale) && !is.null(.scale_reference(context, text))) return(label(text))
  text_canon <- .component_coordinate(context$mv, text)
  text_stripped <- .label_strip_mu(text_canon)
  if (text_stripped %in% .scalar_catalog(context) ||
      !is.null(.block_label(context, .block_sd_label(context, text_stripped))) ||
      text %in% names(.component_scale_local_map(context)) ||
      text_stripped %in% names(.component_scale_local_map(context)) ||
      !is.null(.random_id(context, text))) {
    return(label(text))
  }
  if (!inherits(object, "scalar_posterior")) {
    # In arithmetic, `study: tau(x)` would lose the space after the name.
    random <- grep(": ", c(.scalar_catalog(context), names(.component_scale_local_map(context))), fixed = TRUE, value = TRUE)
    text <- BayesTools::bt_quote_labels(text, c(.statement_names(object), random))
  }
  has_arith <- length(tryCatch(BayesTools::bt_tokens(text, "[+\\-*/]", outside = TRUE)$op,
                               error = function(e) character(0))) > 0L
  if (!has_arith && grepl("^\\((mu|log_tau)\\) ", text)) return(label(text))
  if (has_arith && grepl("\\((mu|log_tau)\\)\\s+", text)) {
    br <- '\\[(?:"(?:\\\\.|[^"\\\\])*"|[^][])*\\]'
    id_seg <- paste0('[[:alpha:]_.][[:alnum:]_.]*(?:', br, ')?')
    pat <- paste0('(?<!`)\\((?:mu|log_tau)\\)\\s+', id_seg,
                  '(?:\\s*:\\s*', id_seg, ')*(?:\\{[1-9][0-9]*\\})?')
    at <- gregexpr(pat, text, perl = TRUE)
    toks <- regmatches(text, at)[[1L]]
    if (length(toks)) {
      regmatches(text, at) <- list(paste0("\u0060", toks, "\u0060"))
    }
  }
  tryCatch(BayesTools::bt_affine(text, label, .affine_scale, .affine_sum,
    calls=c("tau","tau2","tau2_prop","tau_mult","tau2_mult","rho","rho_total")),
    BayesTools_hypothesis_statement = function(e) {
      # Only convert syntax failures from the shared parser. A condition
      # raised by the domain resolver already identifies the target error.
      if (inherits(e, "bt_error")) .invalid(conditionMessage(e))
      stop(e)
    })
}

.project_target <- function(a, target, conditional) {
  if (!is.null(target$cases)) return(.scalar_projection(a, target, conditional))
  w <- target$weights
  result <- bt_project(a$fit, matrix(w, nrow = 1L, dimnames = list(NULL, names(w))),
                       conditional = conditional, event = target$gate)
  valid <- target$defined
  # A condition beyond the inclusion of the tested coefficient
  if (conditional && !is.null(target$given)) valid <- if (is.null(valid)) target$given else valid & target$given
  if (!is.null(valid) && !all(valid)) {
    keep <- valid[result$event]
    if (!any(keep)) .density_stop("No defined conditional correlation rows.", kind = "method")
    result$event <- result$event & valid
    result$atom <- result$atom[keep, , drop = FALSE]
    result$values <- result$values[keep, , drop = FALSE]
  }
  result
}

.prior_at <- function(a, target, threshold, conditional, need = "all") {
  if (!is.null(target$cases)) return(.scalar_prior(target, threshold, conditional, need = need))
  BayesTools::bt_linear_probability(a$fit$model, target$weights, threshold, conditional, target$gate)
}

# Partition probabilities for a single atomic prior component (point mass or
# pure continuous law) at sorted canonical boundaries b_1 < ... < b_m.
# Computing cell differences inside each component before applying mixture
# weights prevents an unrelated structural atom from wiping out small adjacent
# continuous probabilities in IEEE-754 arithmetic.
.cells_from_component <- function(bel_v, abv_v, atm_v) {
  m_b <- length(bel_v)
  if (m_b == 0L) return(1)
  if (any(!is.finite(bel_v)) || any(!is.finite(abv_v)) || any(!is.finite(atm_v)) ||
      any(bel_v < -1e-9 | bel_v > 1 + 1e-9) ||
      any(abv_v < -1e-9 | abv_v > 1 + 1e-9) ||
      any(atm_v < -1e-9 | atm_v > 1 + 1e-9) ||
      any(abs(bel_v + abv_v + atm_v - 1) > 1e-5)) {
    .density_stop("The prior partition probabilities could not be resolved consistently.")
  }
  mass <- numeric(2L * m_b + 1L)
  mass[1L] <- max(0, bel_v[1L])
  for (i in seq_len(m_b)) {
    mass[2L * i] <- max(0, atm_v[i])
    if (i < m_b) {
      left_diff <- bel_v[i + 1L] - (bel_v[i] + atm_v[i])
      right_diff <- abv_v[i] - (abv_v[i + 1L] + atm_v[i + 1L])
      if (left_diff < -1e-5 || right_diff < -1e-5) {
        .density_stop("The prior partition probabilities are not monotone across thresholds.")
      }
      cell <- if (abv_v[i] < bel_v[i + 1L]) right_diff else left_diff
      mass[2L * i + 1L] <- max(0, cell)
    }
  }
  mass[2L * m_b + 1L] <- max(0, abv_v[m_b])
  if (abs(sum(mass) - 1) > 1e-5) {
    .density_stop("The prior partition probabilities do not sum to one.")
  }
  mass
}

# A point of the prior can miss a decimal bound by rounding: 0.1^2 is not
# exactly 0.01. Such a point is on the bound.
.on_bounds <- function(points, bounds) {
  for (at in bounds[is.finite(bounds)]) points[abs(points - at) <= 1e-12 * pmax(abs(points), abs(at))] <- at
  points
}

# One row per point with its total mass. Points that differ only by rounding,
# as .1 * sqrt(.81) and .3 * sqrt(.09), are one.
.point_masses <- function(x, mass) {
  sorted <- sort(unique(x))
  first <- c(TRUE, diff(sorted) > 1e-12 * max(abs(sorted)))
  x <- sorted[first][cumsum(first)[match(x, sorted)]]
  points <- unique(x)
  data.frame(x = points, mass = vapply(points, function(at) sum(mass[x == at]), 0))
}

# Partition probabilities on target's OWN raw scale at strictly increasing
# thresholds t_1 < ... < t_m (no /pivot * pivot round-trip). Deterministic
# scalar branches are evaluated forward in output coordinates without threshold
# inversion. When separate_atoms = TRUE, continuous cells and discrete atoms
# are returned separately so logical regions can test atoms per leaf.
.prior_partition_masses <- function(a, target, thresholds, conditional, separate_atoms = FALSE,
                                    eval_weights = NULL) {
  m_b <- length(thresholds)
  if (m_b == 0L && !separate_atoms) return(1)
  if (!is.null(target$cases)) {
    branches <- .scalar_prior_cases(target, conditional, expand_scale_shift = TRUE)
    probs <- vapply(branches, function(x) x$probability, 0)
    wt_vec <- probs / sum(probs)
    w <- unname(target$weights[1L])
    pos_w <- w > 0
    y_vec <- thresholds / w
    if (isTRUE(target$logged)) y_vec <- exp(y_vec)
    x_vec <- if (target$power == 2L) ifelse(y_vec >= 0, sqrt(pmax(0, y_vec)), y_vec) else y_vec
    mass <- numeric(2L * m_b + 1L)
    atoms <- list()
    for (k in seq_along(branches)) {
      s <- branches[[k]]
      raw_val <- .scalar_raw_point_value(s)
      if (!is.null(raw_val)) {
        if (separate_atoms) {
          atoms[[length(atoms) + 1L]] <- list(probability = wt_vec[k], raw_value = raw_val)
        } else {
          out_val <- .on_bounds(.scalar_forward_value(raw_val, target), thresholds)
          mass <- mass + wt_vec[k] * .cells_from_component(
            as.numeric(out_val < thresholds),
            as.numeric(out_val > thresholds),
            as.numeric(out_val == thresholds)
          )
        }
        next
      }
      if (m_b == 0L) {
        mass[1L] <- mass[1L] + wt_vec[k]
        next
      }
      bel_v <- abv_v <- atm_v <- numeric(m_b)
      for (i in seq_len(m_b)) {
        p <- .scalar_probability(s, x_vec[i], need = "probability")
        bel_v[i] <- if (pos_w) p$below else p$above
        abv_v[i] <- if (pos_w) p$above else p$below
        atm_v[i] <- p$atom
      }
      mass <- mass + wt_vec[k] * .cells_from_component(bel_v, abv_v, atm_v)
    }
    if (separate_atoms) return(list(continuous = mass, atoms = atoms))
    return(mass)
  }
  BayesTools::bt_linear_partition(a$fit$model, target$weights, thresholds, conditional, target$gate,
                                  separate_atoms = separate_atoms, eval_weights = eval_weights)
}

.point_evidence <- function(a, target, threshold, conditional, method, control, label) {
  prior <- .prior_at(a, target, threshold, conditional, need = "density")
  if (prior$atom > 0) {
    stop(errorCondition("A point mass at this null precludes a Savage-Dickey comparison. Resolve inclusion first.",
      class = c("BayesTools_point_mass_at_null", "BayesTools_linear_target_unavailable", "BayesTools_hypothesis_ordinate",
                "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (is.infinite(prior$density)) {
    stop(errorCondition("A point test needs a finite prior ordinate. Test an interior point or an interval.",
      class = c("BayesTools_infinite_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.finite(prior$density) || prior$density <= 0) {
    stop(errorCondition("The prior density must be finite and positive at this point.",
      class = c("BayesTools_zero_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"),
      call = NULL))
  }
  z <- .project_target(a, target, conditional)
  active <- !as.logical(z$atom)
  requested <- threshold
  jacobian <- 1
  variance_zero <- FALSE
  if (is.null(target$cases)) {
    x <- as.numeric(z$values)[active]
  } else {
    x <- z$raw[active]
    multiplier <- unname(target$weights[1L])
    threshold <- threshold / multiplier
    jacobian <- abs(multiplier)
    if (isTRUE(target$logged)) {
      threshold <- exp(threshold)
      jacobian <- jacobian / threshold
    }
    if (target$power == 2L) {
      if (threshold == 0) {
        variance_zero <- TRUE
        x <- x^2
      } else {
        threshold <- sqrt(threshold)
        jacobian <- jacobian * 2 * threshold
      }
    }
  }
  if (!length(x)) .density_stop("No continuous draws under the requested event.")
  diagnostics <- NULL
  log_density <- NULL
  warnings <- character()
  if (method %in% c("qCMDE", "IWMDE")) {
    estimate <- .ordinate_result(a, target, z, threshold, method, control, label,
                                 variance_scale = variance_zero)
    density <- estimate$density
    diagnostics <- estimate$diagnostics
  } else {
    if (length(x) < 2L || !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      .density_stop("Continuous density estimation requires varying draws.")
    }
    bounds <- if (!is.null(target$cases)) .scalar_bounds(z) else {
      BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate)
    }
    if (variance_zero) bounds <- pmax(0, bounds)^2
    x_range <- range(x)
    null_at_boundary <- any(is.finite(bounds) & threshold == bounds)
    if ((threshold < x_range[1L] || threshold > x_range[2L]) && !null_at_boundary) {
      warnings <- c(warnings, paste0(
        "Posterior samples do not span both sides of the null hypothesis. ",
        "The Savage-Dickey density ratio is likely to be overestimated."
      ))
    }
    if (method == "normal") {
      log_density <- log(mean(active)) + stats::dnorm(threshold, mean(x), stats::sd(x), log = TRUE)
      if (is.na(log_density)) .density_stop("The posterior density is unavailable at the point.")
      density <- exp(log_density)
    } else {
      bw <- stats::bw.nrd0(x)
      if (!is.finite(bw) || bw <= 0 || threshold < bounds[1L] || threshold > bounds[2L]) {
        .density_stop("The posterior density is unavailable at the point.")
      }
      terms <- -0.5 * ((threshold - x) / bw)^2
      if (is.finite(bounds[1L])) terms <- c(terms, -0.5 * ((threshold - (2 * bounds[1L] - x)) / bw)^2)
      if (is.finite(bounds[2L])) terms <- c(terms, -0.5 * ((threshold - (2 * bounds[2L] - x)) / bw)^2)
      m_t <- max(terms)
      if (!is.finite(m_t)) {
        .density_stop("The posterior density is unavailable at the point.")
      }
      log_density <- log(length(x) / length(z$values)) - log(length(x) * bw * sqrt(2 * pi)) +
        m_t + log(sum(exp(terms - m_t)))
      if (!is.finite(log_density)) {
        .density_stop("The posterior density is unavailable at the point.")
      }
      density <- exp(log_density)
    }
  }
  if (jacobian <= 0) .density_stop("The point transformation is singular.", kind = "method")
  density <- density / jacobian
  log_density <- if (is.null(log_density)) log(density) else log_density - log(jacobian)
  if (!is.null(diagnostics)) {
    diagnostics$requested_value <- requested
    diagnostics$ordinate <- density
    diagnostics$log_ordinate <- log_density
  }
  list(log_bf = log(prior$density) - log_density, prior_density = prior$density,
       posterior_density = density, diagnostics = diagnostics, warnings = warnings,
       event = z$event, contributors = z$contributors[[1L]])
}

# Partition a scalar axis at the distinct thresholds. The open intervals
# and individual endpoints are separate cells, so complements and unions
# preserve spikes instead of assigning all boundary mass to one side.
.region_expression <- function(object, lhs, standardized, conditional, method, control, component, parameter) {
  parts <- list()
  names <- .statement_names(object)
  visit <- function(text) {
    text <- trimws(text)
    for (symbol in c("\\|", "&")) {
      pieces <- BayesTools::bt_tokens(text, symbol, outside = TRUE, labels = names)
      if (length(pieces$op)) {
        if (any(!nzchar(pieces$terms))) BayesTools::bt_hypothesis_error("Use one & or | between two regions.")
        return(list(op = pieces$op[1L], children = lapply(pieces$terms, visit)))
      }
    }
    if (startsWith(text, "!")) return(list(op = "!", children = list(visit(substring(text, 2L)))))
    if (startsWith(text, "(") && endsWith(text, ")") &&
        !length(BayesTools::bt_tokens(text, "[<>=]", outside = TRUE, labels = names)$op)) {
      return(visit(substr(text, 2L, nchar(text) - 1L)))
    }
    if (length(BayesTools::bt_tokens(text, "[&|]", labels = names)$op)) BayesTools::bt_hypothesis_error("Use parentheses around complete region expressions.")
    leaf <- .test_piece(object, text, standardized, conditional, method, control, component, parameter, leaf = TRUE)
    if (leaf$kind != "region") BayesTools::bt_hypothesis_error("Combine inequalities and intervals in logical regions.")
    parts[[length(parts) + 1L]] <<- leaf
    list(index = length(parts))
  }
  tree <- visit(lhs)
  use_decl <- all(vapply(parts, function(p) .same_target_direction(p, parts[[1L]])$declared, logical(1)))
  piv_of <- function(p) if (use_decl) p$declared_pivot else p$pivot
  ref_idx <- which.max(abs(vapply(parts, piv_of, 0)))
  ref <- parts[[ref_idx]]
  for (part in parts) {
    if (!.same_target_direction(part, ref)$ok || !setequal(part$groups, ref$groups) ||
        !identical(part$event, ref$event)) BayesTools::bt_hypothesis_error("Logical regions need one scalar target and inclusion event.")
  }
  # Project each leaf onto ref$target's OWN raw scale, avoiding /pivot * pivot
  # rounding when pivots match up to sign so exact structural atoms are preserved.
  ref_ranges <- vector("list", length(parts))
  ref_incs <- vector("list", length(parts))
  ref_piv <- piv_of(ref)
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    part_piv <- piv_of(part)
    if (part_piv == ref_piv) {
      ref_ranges[[i]] <- part$raw_range
      ref_incs[[i]] <- part$raw_inclusive
    } else if (part_piv == -ref_piv) {
      ref_ranges[[i]] <- rev(-part$raw_range)
      ref_incs[[i]] <- rev(part$raw_inclusive)
    } else {
      sc <- ref_piv / part_piv
      rr <- part$raw_range * sc
      if (sc < 0) {
        ref_ranges[[i]] <- rev(rr)
        ref_incs[[i]] <- rev(part$raw_inclusive)
      } else {
        ref_ranges[[i]] <- rr
        ref_incs[[i]] <- part$raw_inclusive
      }
    }
  }
  boundaries <- sort(unique(unlist(lapply(ref_ranges, function(rr) rr[is.finite(rr)]))))
  a <- .inference_context(object)
  is_linear <- is.null(ref$target$cases)
  eval_w <- if (is_linear) lapply(parts, function(part) part$target$weights) else NULL
  part_res <- .prior_partition_masses(a, ref$target, boundaries, conditional,
                                      separate_atoms = TRUE, eval_weights = eval_w)
  mass_cont <- part_res$continuous
  cells <- seq_along(mass_cont)
  evaluate <- function(node, sample) {
    if (!is.null(node$index)) {
      part <- parts[[node$index]]
      if (sample) return(part$indicator)
      rr <- ref_ranges[[node$index]]
      ii <- ref_incs[[node$index]]
      lower <- 2L * match(rr[1L], boundaries, nomatch = 0L)
      upper <- 2L * match(rr[2L], boundaries, nomatch = length(boundaries) + 1L)
      return((cells > lower | (ii[1L] & cells == lower)) &
             (cells < upper | (ii[2L] & cells == upper)))
    }
    children <- lapply(node$children, evaluate, sample = sample)
    switch(node$op, "!" = !children[[1L]], "&" = Reduce("&", children), "|" = Reduce("|", children))
  }
  selected <- evaluate(tree, FALSE)
  p <- sum(mass_cont[selected])
  p_comp <- sum(mass_cont[!selected])
  if (length(part_res$atoms)) {
    eval_atom <- function(node, leaf_bools) {
      if (!is.null(node$index)) return(leaf_bools[node$index])
      children <- lapply(node$children, eval_atom, leaf_bools = leaf_bools)
      switch(node$op, "!" = !children[[1L]], "&" = Reduce("&", children), "|" = Reduce("|", children))
    }
    for (atom in part_res$atoms) {
      leaf_bools <- vapply(seq_along(parts), function(i) {
        part <- parts[[i]]
        val <- if (is_linear) {
          atom$values[i]
        } else {
          .on_bounds(.scalar_forward_value(atom$raw_value, part$target), part$raw_range)
        }
        rr <- part$raw_range
        ii <- part$raw_inclusive
        (val > rr[1L] || (ii[1L] && val == rr[1L])) &&
          (val < rr[2L] || (ii[2L] && val == rr[2L]))
      }, logical(1))
      if (eval_atom(tree, leaf_bools)) {
        p <- p + atom$probability
      } else {
        p_comp <- p_comp + atom$probability
      }
    }
  }
  ref$label <- lhs
  ref$complement <- paste0("!(", lhs, ")")
  ref$indicator <- evaluate(tree, TRUE)
  ref$p <- p
  ref$p_comp <- p_comp
  ref$q <- mean(ref$indicator)
  if (!is.finite(ref$p) || ref$p <= 0 || ref$p > 1 || ref$q <= 0) {
    .invalid("The region needs positive prior and sampled posterior support.")
  }
  ref$score <- log(ref$q) - log(ref$p)
  ref$logical <- TRUE
  ref
}

.test_piece <- function(object, lhs, standardized, conditional, method, control, component, parameter,
                        leaf = FALSE) {
  names <- .statement_names(object)
  if (!leaf && (length(BayesTools::bt_tokens(lhs, "[&|]", labels = names)$op) || startsWith(lhs, "!") ||
      (startsWith(lhs, "(") && endsWith(lhs, ")") && !length(BayesTools::bt_tokens(lhs, "[<>=]", TRUE, names)$op)))) {
    return(.region_expression(object, lhs, standardized, conditional, method, control, component, parameter))
  }
  a <- .inference_context(object)
  if (identical(lhs, "unconstrained")) return(list(label = lhs, score = 0, kind = "full", p = 1, q = 1))
  inequality <- "(<=|>=|==|!=|=|<|>)"
  parsed <- BayesTools::bt_tokens(lhs, inequality, labels = names)
  op <- parsed$op
  terms <- parsed$terms
  if (!length(op) || length(op) > 2L || length(terms) != length(op) + 1L || any(!nzchar(terms))) {
    .invalid("Use a point, direction or interval comparison.")
  }
  parse_side <- function(x) {
    .affine(x, object, standardized, component)
  }
  if (length(op) == 2L) {
    target <- parse_side(terms[2L])
    lower <- parse_side(terms[1L])
    upper <- parse_side(terms[3L])
    if (length(lower$weights) || length(upper$weights) || !all(op %in% c("<", "<=")) ||
        lower$offset >= upper$offset) .invalid("Specify an increasing interval with numeric endpoints.")
    label <- terms[2L]
    bounds <- c(lower$offset, upper$offset) - target$offset
  } else {
    target <- parse_side(terms[1L])
    right <- parse_side(terms[2L])
    label <- if (length(target$weights) && length(right$weights)) {
      paste(terms[1L], "-", terms[2L])
    } else if (!length(target$weights) && length(right$weights)) {
      terms[2L]
    } else {
      terms[1L]
    }
    target <- .affine_sum(target, .affine_scale(right, -1))
    bounds <- -target$offset
  }
  if (any(!is.finite(bounds))) .invalid("Hypothesis bounds must be finite.")
  if (length(target$dynamic)) {
    target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
    .require_affine(target)
  }
  if (!length(target$weights) || !any(target$weights != 0)) {
    stop(errorCondition("The statement must test a nonconstant target.",
                        class = c("BayesTools_linear_target_unavailable", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.null(parameter) && !identical(parameter, target$term)) .invalid("The hypothesis does not refer to the selected parameter.")
  point <- op[1L] %in% c("=", "==", "!=")
  if (leaf && point) BayesTools::bt_hypothesis_error("Use inequalities or intervals in a logical region.")
  kind <- if (point) "point" else "region"
  if (point) {
    range <- rep(bounds, 2L)
    inclusive <- c(TRUE, TRUE)
  } else if (length(op) == 2L) {
    range <- bounds
    inclusive <- op == "<="
  } else {
    lower <- startsWith(op, ">")
    range <- if (lower) c(bounds, Inf) else c(-Inf, bounds)
    inclusive <- rep(endsWith(op, "="), 2L)
  }
  # Preserve exact raw bounds/inclusivity for atom-exact partitions while also
  # keeping the canonical axis for cross-statement disjointness checks.
  raw_range <- range
  raw_inclusive <- inclusive
  pivot <- unname(target$weights[which.max(abs(target$weights))])
  range <- range / pivot
  if (pivot < 0) {
    range <- rev(range)
    inclusive <- rev(inclusive)
  }
  groups <- if (!is.null(target$gate)) target$gate else {
    unique(unname(a$fit$model$groups[names(target$weights)[target$weights != 0]]))
  }
  pos_pivot <- abs(pivot)
  pos_range <- if (pivot < 0) rev(-raw_range) else raw_range
  pos_inclusive <- if (pivot < 0) rev(raw_inclusive) else raw_inclusive
  decl_pivot <- NULL
  decl_dir <- NULL
  if (!is.null(target$declared_base) && length(target$declared_base)) {
    decl <- target$declared_base[order(names(target$declared_base))]
    base_piv <- unname(decl[which.max(abs(decl))])
    decl_dir <- decl / base_piv
    decl_pivot <- target$declared_scale * base_piv
  }
  piece <- list(label = lhs, kind = kind, parameter = label, component = target$component,
                direction = target$weights / pivot, groups = groups,
                condition_text = target$condition_text,
                range = range, inclusive = inclusive,
                pivot = pivot, target = target,
                raw_range = raw_range, raw_inclusive = raw_inclusive,
                pos_pivot = pos_pivot, pos_range = pos_range, pos_inclusive = pos_inclusive,
                declared_pivot = decl_pivot, declared_direction = decl_dir)
  if (point) {
    result <- .point_evidence(a, target, bounds, conditional, method, control, label)
    if (is.null(target$gate)) piece$groups <- result$contributors
    piece$event <- result$event
    piece$score <- -result$log_bf
    piece$diagnostics <- result$diagnostics
    piece$warnings <- result$warnings
    piece$prior_density <- result$prior_density
    piece$posterior_density <- result$posterior_density
    piece$method <- method
    piece$label <- paste(terms[1L], "=", terms[2L])
    piece$complement <- paste(terms[1L], "!=", terms[2L])
    piece$negated <- op[1L] == "!="
  } else {
    z <- .project_target(a, target, conditional)
    x <- as.numeric(z$values)
    fixed <- as.logical(z$atom)
    if (!is.null(target$cases)) x[fixed] <- .on_bounds(x[fixed], bounds)
    if (length(op) == 2L) {
      if (!leaf) {
        mass <- .prior_partition_masses(a, target, bounds, conditional)
        sel <- c(FALSE, op[1L] == "<=", TRUE, op[2L] == "<=", FALSE)
        p <- sum(mass[sel])
        p_comp <- sum(mass[!sel])
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- (x > bounds[1L] | op[1L] == "<=" & x == bounds[1L]) &
                (x < bounds[2L] | op[2L] == "<=" & x == bounds[2L])
      other <- paste0("not (", lhs, ")")
    } else {
      if (!leaf) {
        mass <- .prior_partition_masses(a, target, bounds, conditional)
        p <- if (startsWith(op, ">")) mass[3L] else mass[1L]
        p_comp <- if (startsWith(op, ">")) mass[1L] else mass[3L]
        if (endsWith(op, "=")) p <- p + mass[2L] else p_comp <- p_comp + mass[2L]
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- switch(op, ">" = x > bounds, ">=" = x >= bounds,
                           "<" = x < bounds, "<=" = x <= bounds)
      inverse <- switch(op, ">" = "<=", ">=" = "<", "<" = ">=", "<=" = ">")
      other <- paste(terms[1L], inverse, terms[2L])
    }
    q <- mean(inside)
    piece$indicator <- inside
    piece$chain <- a$chain
    if (!leaf && (!is.finite(p) || p <= 0 || p > 1 || q <= 0)) {
      .invalid("The region needs positive prior and sampled posterior support.")
    }
    if (is.null(target$gate)) piece$groups <- z$contributors[[1L]]
    piece$event <- z$event
    if (!leaf) piece$score <- log(q) - log(p)
    piece$method <- "region"
    piece$p <- p
    piece$p_comp <- p_comp
    piece$q <- q
    piece$complement <- other
  }
  piece
}

.exact_cross_diff <- function(a1, b1, a2, b2) {
  if (a1 == 0 || b1 == 0) return(-sign(a2) * sign(b2))
  if (a2 == 0 || b2 == 0) return(sign(a1) * sign(b1))
  ea <- floor(log2(max(abs(a1), abs(a2))))
  eb <- floor(log2(max(abs(b1), abs(b2))))
  sa <- 2^(-ea)
  sb <- 2^(-eb)
  x1 <- a1 * sa; y1 <- b1 * sb
  x2 <- a2 * sa; y2 <- b2 * sb
  split_c <- 134217729
  p1 <- x1 * y1
  cx1 <- split_c * x1; x1h <- cx1 - (cx1 - x1); x1l <- x1 - x1h
  cy1 <- split_c * y1; y1h <- cy1 - (cy1 - y1); y1l <- y1 - y1h
  e1 <- ((x1h * y1h - p1) + x1h * y1l + x1l * y1h) + x1l * y1l
  p2 <- x2 * y2
  cx2 <- split_c * x2; x2h <- cx2 - (cx2 - x2); x2l <- x2 - x2h
  cy2 <- split_c * y2; y2h <- cy2 - (cy2 - y2); y2l <- y2 - y2h
  e2 <- ((x2h * y2h - p2) + x2h * y2l + x2l * y2h) + x2l * y2l
  dp <- p1 - p2
  if (abs(dp) > 4 * .Machine$double.eps * max(abs(p1), abs(p2))) return(dp)
  dp + (e1 - e2)
}

.same_target_direction <- function(a, b) {
  same_decl <- !is.null(a$declared_direction) && !is.null(b$declared_direction) &&
    identical(names(a$declared_direction), names(b$declared_direction)) &&
    all(abs(a$declared_direction - b$declared_direction) <=
        8 * .Machine$double.eps * pmax(1, abs(a$declared_direction), abs(b$declared_direction)))
  list(ok = identical(a$direction, b$direction) || same_decl, declared = same_decl)
}

.test_partition <- function(pieces, pairwise, ctx = NULL, conditional = TRUE) {
  ref <- pieces[[1L]]
  for (i in seq_along(pieces)) {
    a <- pieces[[i]]
    if (a$kind == "full" || isTRUE(a$negated) || isTRUE(a$logical)) BayesTools::bt_hypothesis_error("Use disjoint points and regions.")
    if (!.same_target_direction(a, ref)$ok || !setequal(a$groups, ref$groups) ||
        (!is.null(a$event) && !is.null(ref$event) && !identical(a$event, ref$event))) {
      BayesTools::bt_hypothesis_error("Compare hypotheses on the same target and inclusion event.")
    }
    for (j in seq_len(i - 1L)) {
      b <- pieces[[j]]
      separated <- function(left, right) {
        use_decl <- .same_target_direction(left, right)$declared
        p_l_s <- if (use_decl) left$declared_pivot else left$pivot
        p_r_s <- if (use_decl) right$declared_pivot else right$pivot
        r_l <- if (p_l_s < 0) -left$raw_range[1L] else left$raw_range[2L]
        l_r <- if (p_r_s < 0) -right$raw_range[2L] else right$raw_range[1L]
        if (!is.finite(r_l) || !is.finite(l_r)) return(FALSE)
        inc_l <- if (p_l_s < 0) left$raw_inclusive[1L] else left$raw_inclusive[2L]
        inc_r <- if (p_r_s < 0) right$raw_inclusive[2L] else right$raw_inclusive[1L]
        q_l <- r_l / abs(p_l_s)
        q_r <- l_r / abs(p_r_s)
        if (!is.finite(q_l) || !is.finite(q_r) ||
            (r_l != 0 && q_l == 0) || (l_r != 0 && q_r == 0)) {
          BayesTools::bt_hypothesis_error("Hypothesis bounds are outside representable floating-point range.")
        }
        scale_q <- max(abs(q_l), abs(q_r))
        tol_q <- if (scale_q == 0) 0 else 8 * .Machine$double.eps * scale_q
        if (q_l < q_r - tol_q) return(TRUE)
        if (q_l > q_r + tol_q) return(FALSE)
        if (p_l_s == p_r_s) {
          return(r_l < l_r || (r_l == l_r && !(inc_l && inc_r)))
        }
        if (left$kind == "point" || right$kind == "point") {
          cd <- .exact_cross_diff(r_l, abs(p_r_s), l_r, abs(p_l_s))
          return(cd < 0 || (cd == 0 && !(inc_l && inc_r)))
        }
        # Within a few ULPs across distinct pivots: verify disjointness directly
        # under the exact forward IEEE-754 inequalities on neighboring doubles.
        ulp_of <- function(u) {
          if (u == 0) .Machine$double.xmin else max(2^(-1074), 2^(floor(log2(abs(u))) - 52))
        }
        u_grid <- unique(c(
          q_l, q_r, 0.5 * (q_l + q_r),
          q_l + (-4:4) * ulp_of(q_l),
          q_r + (-4:4) * ulp_of(q_r)
        ))
        in_piece <- function(pk, p_s, u) {
          v <- p_s * u
          if (any(!is.finite(v))) {
            BayesTools::bt_hypothesis_error("Hypothesis bounds are outside representable floating-point range.")
          }
          rr <- pk$raw_range
          ii <- pk$raw_inclusive
          (v > rr[1L] | (ii[1L] & v == rr[1L])) &
            (v < rr[2L] | (ii[2L] & v == rr[2L]))
        }
        !any(in_piece(left, p_l_s, u_grid) & in_piece(right, p_r_s, u_grid))
      }
      if (!separated(a, b) && !separated(b, a)) BayesTools::bt_hypothesis_error("The specified hypotheses overlap.")
    }
  }
  reg_idx <- which(vapply(pieces, function(p) !is.null(p$indicator), logical(1)))
  if (length(reg_idx) > 1L) {
    hits_post <- Reduce(`+`, lapply(pieces[reg_idx], function(p) as.integer(p$indicator)))
    if (any(hits_post > 1L)) BayesTools::bt_hypothesis_error("The specified hypotheses overlap.")
  }
  if (!is.null(ctx) && !is.null(ref$target)) {
    is_linear <- is.null(ref$target$cases)
    eval_w <- if (is_linear) lapply(pieces, function(p) p$target$weights) else NULL
    atoms <- .prior_partition_masses(ctx, ref$target, numeric(0), conditional,
                                     separate_atoms = TRUE, eval_weights = eval_w)$atoms
    for (atom in atoms) {
      hits <- vapply(seq_along(pieces), function(k) {
        pk <- pieces[[k]]
        val <- if (is_linear) atom$values[k] else .on_bounds(.scalar_forward_value(atom$raw_value, pk$target), pk$raw_range)
        rr <- pk$raw_range
        ii <- pk$raw_inclusive
        (val > rr[1L] || (ii[1L] && val == rr[1L])) &&
          (val < rr[2L] || (ii[2L] && val == rr[2L]))
      }, logical(1))
      if (sum(hits) > 1L) BayesTools::bt_hypothesis_error("The specified hypotheses overlap.")
    }
  }
  score <- vapply(pieces, function(x) x$score, numeric(1L))
  contrasts <- lapply(seq_along(pieces), function(i) {
    others <- score[-i]
    peak <- max(others)
    mass <- exp(others - peak)
    .test_ratio(pieces[[i]], list(kind = "others", label = "others", members = pieces[-i],
                                 weights = mass / sum(mass), score = peak + log(mean(mass))))
  })
  pairs <- list()
  if (pairwise) {
    for (i in seq_along(pieces)) {
      for (j in which(seq_along(pieces) > i)) {
        pairs[[length(pairs) + 1L]] <- .test_ratio(pieces[[i]], pieces[[j]])
      }
    }
  }
  list(tests = contrasts, pairs = pairs)
}

# Influence values for region probabilities use each posterior indicator
# on the common retained population. Combining them before computing the
# variance retains their covariance, including overlapping regions.
.evidence_error_pct <- function(left, right) {
  parts <- list(left, right)
  weights <- c(1, -1)
  if (right$kind == "others") {
    parts <- c(list(left), right$members)
    weights <- c(1, -right$weights)
  }
  score <- NULL
  chain <- NULL
  error <- 0
  for (j in seq_along(parts)) {
    part <- parts[[j]]
    if (part$kind == "point") {
      if (is.null(part$diagnostics)) return(NA_real_)
      # Point estimates lack paired influence scores. Add their weighted
      # standard errors as a bound without assuming independence.
      error <- error + abs(weights[j]) * part$diagnostics$relative_mcse
    } else if (!is.null(part$indicator)) {
      if (is.null(score)) {
        score <- numeric(length(part$event))
        chain <- part$chain
      }
      keep <- part$event
      if (length(keep) != length(score) || !identical(chain, part$chain) ||
          sum(keep) != length(part$indicator)) {
        BayesTools::bt_hypothesis_error("The region scores need aligned posterior draws.")
      }
      # Linearize log P(region | event) on the original timeline. Rows
      # outside the event have zero influence, preserving distances and lags.
      score[keep] <- score[keep] + weights[j] * (part$indicator / part$q - 1) / mean(keep)
    }
  }
  if (!is.null(score)) error <- error + BayesTools::bt_mean_mcse(score, chain)
  100 * error
}

.test_ratio <- function(left, right) {
  if (left$kind == "full" && right$kind == "full") BayesTools::bt_hypothesis_error("Both sides are unconstrained.")
  if (left$kind != "full" && !right$kind %in% c("full", "others") &&
      (!.same_target_direction(left, right)$ok || !setequal(left$groups, right$groups))) {
    BayesTools::bt_hypothesis_error("Compare the same target and inclusion event.")
  }
  target <- if (left$kind == "full") right else left
  members <- if (right$kind == "others") right$members else list(right)
  parts <- c(list(left), members)
  points <- Filter(function(part) part$kind == "point", parts)
  point <- if (length(points)) points[[1L]] else right
  diagnostics <- do.call(rbind, unname(lapply(points, function(part) part$diagnostics)))
  point_notes <- unlist(lapply(points, function(part) part$warnings), use.names = FALSE)
  notes <- unique(c(diagnostics$warnings[nzchar(diagnostics$warnings)], point_notes[nzchar(point_notes)]))
  log_bf <- left$score - right$score
  if (is.nan(log_bf)) {
    .density_stop("The Bayes factor ratio is undefined from non-finite point densities.")
  }
  list(log_bf = log_bf, parameter = target$parameter, component = target$component,
       method = if (point$kind == "point") {
         indirect <- !left$kind %in% c("full", "others") && !right$kind %in% c("full", "others")
         paste0(if (indirect) "transitive ", "Savage-Dickey (", point$method, ")")
       } else if ("unconstrained" %in% c(left$label, right$label)) "encompassing prior" else "prior-posterior odds",
       error = .evidence_error_pct(left, right),
       groups = target$groups, condition_text = target$condition_text, event = target$event, alternative = left$label, null = right$label,
       prior_prob_alt = left[["p"]], posterior_prob_alt = left[["q"]],
       prior_prob_null = right[["p"]], posterior_prob_null = right[["q"]],
       prior_density = point$prior_density, posterior_density = point$posterior_density,
       warning = if (length(notes)) paste(notes, collapse = " / ") else NA_character_,
       diagnostics = diagnostics)
}

# Expand a whole factor through the same level selectors as an explicit
# comparison. A structural reference row cannot support a point density,
# but that does not remove any estimable sibling from the output.
.factor_hypotheses <- function(object, statement, standardized, component) {
  if (inherits(object, "scalar_posterior")) return(NULL)
  a <- .analysis(object)
  terms <- unique(c(a$design$terms, a$scale$terms))
  factors <- union(names(a$design$levels), names(a$scale$levels))
  if (!length(factors)) return(NULL)
  terms <- terms[vapply(strsplit(terms, ":", fixed = TRUE), function(x) any(x %in% factors), logical(1))]
  names <- .statement_names(object)
  sides <- BayesTools::bt_tokens(statement, "\\s+vs\\s+", labels = names)$terms
  operands <- lapply(sides, function(x) BayesTools::bt_tokens(x, "(<=|>=|==|!=|=|<|>)", labels = names))
  bare <- unique(unlist(lapply(operands, function(x) x$terms), use.names = FALSE))
  unquoted <- ifelse(startsWith(bare, "\u0060") & endsWith(bare, "\u0060") & nchar(bare) >= 2L,
                     substr(bare, 2L, nchar(bare) - 1L), bare)
  clean <- ifelse(unquoted %in% terms, unquoted,
                  BayesTools::bt_term_label(sub("^(\\(mu\\) |\\(log_tau\\) |mu_|scale:|log_tau_)", "", unquoted)))
  which_term <- which(clean %in% terms)
  if (length(which_term) != 1L) return(NULL)
  raw_name <- bare[which_term]
  name <- unquoted[which_term]
  quoted <- !identical(raw_name, name)
  target_name <- name
  target_component <- component
  if (startsWith(target_name, "(mu) ")) {
    if (!target_component %in% c("auto", "location", "mods")) .invalid("A location label needs the location component.")
    target_name <- sub("^\\(mu\\) ", "", target_name)
    target_component <- "mods"
  } else if (startsWith(target_name, "(log_tau) ")) {
    if (!target_component %in% c("auto", "scale")) .invalid("A scale label needs the scale component.")
    target_name <- paste0("scale:", sub("^\\(log_tau\\) ", "", target_name))
    target_component <- "scale"
  }
  requested <- .target(object, target_name, standardized, component = target_component, keep_reference = TRUE)
  labels <- rownames(requested$weights)
  if (!length(labels)) return(NULL)
  prefix_str <- ""
  if (startsWith(name, "(mu) ")) prefix_str <- "(mu) "
  else if (startsWith(name, "(log_tau) ")) prefix_str <- "(log_tau) "
  else if (startsWith(name, "scale:")) prefix_str <- "scale:"
  else if (startsWith(name, "log_tau_") && !name %in% terms) prefix_str <- "log_tau_"
  else if (startsWith(name, "mu_") && !name %in% terms) prefix_str <- "mu_"
  replacement <- paste0(prefix_str, labels)
  display_token <- if (quoted) paste0("\u0060", replacement, "\u0060") else replacement
  values <- vapply(display_token, function(label) {
    comparisons <- vapply(operands, function(part) {
      tokens <- part$terms
      tokens[tokens == raw_name] <- label
      left <- paste(c(rbind(tokens[-length(tokens)], part$op)), collapse = " ")
      trimws(paste(left, tokens[length(tokens)]))
    }, "")
    paste(comparisons, collapse = " vs ")
  }, "", USE.NAMES = FALSE)
  setNames(values, replacement)
}

.inference_context <- function(object) {
  if (inherits(object, "scalar_posterior")) return(object)
  .analysis(object)
}

.test_statement <- function(object, statement, standardized, conditional, method, control,
                            component, parameter, pairwise, piece_cache = NULL) {
  parts <- BayesTools::bt_tokens(statement, "\\s+vs\\s+", labels = .statement_names(object))$terms
  if (length(parts) == 2L && grepl("!=", parts[1L], fixed = TRUE) &&
      identical(gsub("\\s", "", sub("!=", "=", parts[1L], fixed = TRUE)), gsub("\\s", "", parts[2L]))) {
    parts <- parts[2L]
  }
  pieces <- lapply(parts, function(x) {
    key <- trimws(x)
    can_cache <- !is.null(piece_cache) && nzchar(key) && nchar(key, type = "bytes") <= 1000L
    if (can_cache && exists(key, envir = piece_cache, inherits = FALSE)) {
      entry <- get(key, envir = piece_cache, inherits = FALSE)
      for (w in entry$warnings) warning(w)
      return(entry$value)
    }
    captured <- list()
    res <- withCallingHandlers(
      .test_piece(object, x, standardized, conditional, method, control, component, parameter),
      warning = function(w) {
        captured[[length(captured) + 1L]] <<- w
      }
    )
    if (can_cache) assign(key, list(value = res, warnings = captured), envir = piece_cache)
    res
  })
  if (length(pieces) > 2L) return(.test_partition(pieces, pairwise, .inference_context(object), conditional))
  first <- pieces[[1L]]
  if (length(pieces) == 1L) {
    if (first$kind == "full") BayesTools::bt_hypothesis_error("Supply a point or region.")
    if (first$kind == "point") {
      test <- .test_ratio(list(kind = "full", score = 0, label = first$complement), first)
    } else {
      p_comp <- if (!is.null(first$p_comp)) first$p_comp else 1 - first$p
      if (!is.finite(p_comp) || p_comp <= 0 || first$q >= 1) {
        .invalid("The complement needs positive prior and posterior support.")
      }
      other <- list(kind = "full", label = first$complement, score = log1p(-first$q) - log(p_comp),
                    p = p_comp, q = 1 - first$q, indicator = !first$indicator,
                    event = first$event, chain = first$chain)
      test <- .test_ratio(first, other)
    }
  } else {
    for (i in seq_along(pieces)) {
      if (isTRUE(pieces[[i]]$negated)) pieces[[i]] <- list(kind = "full", score = 0, label = parts[i])
    }
    test <- .test_ratio(pieces[[1L]], pieces[[2L]])
  }
  list(tests = list(test), pairs = list())
}

.hypothesis_table <- function(object, statements, standardized, conditional, logBF, BF01, method,
                              control, component, parameter, densities, probabilities, methods, pairwise) {
  a <- .inference_context(object)
  .flag(standardized, "standardized_coefficients")
  .flag(conditional, "conditional")
  if (.averages_spikes(a)) conditional <- FALSE
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(densities, "include_densities")
  .flag(probabilities, "include_probabilities")
  .flag(methods, "include_method")
  .flag(pairwise, "include_pairwise")
  if (!is.character(statements) || !length(statements) || anyNA(statements) || any(!nzchar(statements))) {
    .invalid("Use one or more hypothesis strings.")
  }
  if (!is.character(component) || length(component) != 1L || !component %in% c("auto", "mods", "location", "scale", "random", "bias")) {
    .unsupported("This hypothesis component")
  }
  method <- .density_method(method)
  control <- .density_controls(method, control)
  piece_cache <- new.env(parent = emptyenv())
  run <- function(statement) {
    .test_statement(object, statement, standardized, conditional, method, control,
                    component, parameter, pairwise, piece_cache = piece_cache)
  }
  batches <- list()
  for (statement in statements) {
    levels <- .factor_hypotheses(object, statement, standardized, component)
    if (is.null(levels)) {
      batches[[length(batches) + 1L]] <- run(statement)
    } else for (j in seq_along(levels)) {
      missing <- function(e) {
        row <- list(parameter = names(levels)[j], component = component, warning = conditionMessage(e),
                    alternative = levels[[j]], null = NA_character_, log_bf = NA_real_, method = "unavailable")
        list(tests = list(row), pairs = list())
      }
      batches[[length(batches) + 1L]] <- tryCatch(run(levels[[j]]),
        BayesTools_linear_target_unavailable = missing, BayesTools_hypothesis_ordinate = missing)
    }
  }
  format_rows <- function(tests, id, title, comp) {
    # Statements about a single model average over the spikes of its priors.
    if (.averages_spikes(a)) tests <- lapply(tests, function(test) replace(test, "event", list(NULL)))
    .format_tests(tests, conditional, logBF, BF01, densities, probabilities, methods,
                  id = id, title = title, component = comp)
  }
  main <- format_rows(do.call(c, unname(lapply(batches, "[[", "tests"))),
                      id = "hypothesis", title = NULL, comp = "hypothesis")
  pairs <- do.call(c, unname(lapply(batches, "[[", "pairs")))
  if (length(pairs)) {
    pw <- format_rows(pairs, id = "hypothesis/pairwise", title = "Pairwise comparisons",
                      comp = "hypothesis/pairwise")
    out_set <- BayesTools::bt_table_set(
      tables = list("hypothesis" = main, "hypothesis/pairwise" = pw),
      id = "BayesTools_hypothesis_BF",
      metadata = list(density_diagnostics = main$metadata$density_diagnostics)
    )
    class(out_set) <- c("BayesTools_hypothesis_BF", class(out_set))
    return(out_set)
  }
  class(main) <- c("BayesTools_hypothesis_BF", class(main))
  main
}

.format_tests <- function(tests, conditional, logBF, BF01, densities, probabilities, methods,
                          id = "hypothesis", title = NULL, component = "hypothesis") {
  column <- function(fld, fallback = NA_real_) {
    vapply(tests, function(result) if (is.null(result[[fld]])) fallback else result[[fld]],
           fallback, USE.NAMES = FALSE)
  }
  raw_log_bf10 <- column("log_bf")
  log_values <- raw_log_bf10 * if (BF01) -1 else 1
  export_bf <- paste0(if (logBF) "log", if (BF01) "BF01" else "BF10")
  bf_title <- if (logBF) paste0("log(", if (BF01) "BF01" else "BF10", ")") else if (BF01) "BF01" else "BF10"

  df <- data.frame(
    warning = column("warning", NA_character_),
    Alternative = column("alternative", ""),
    Null = column("null", ""),
    BF = if (logBF) log_values else exp(log_values),
    BF_error = column("error"),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  col_specs <- list(
    BayesTools::bt_column_spec("warning", "warning", type = "string", visible = FALSE),
    BayesTools::bt_column_spec("Alternative", "Alternative:", type = "string"),
    BayesTools::bt_column_spec("Null", "Null:", type = "string"),
    BayesTools::bt_column_spec(
      "BF", bf_title, type = "bf",
      bf = list(kind = "hypothesis", direction = if (BF01) "01" else "10",
                scale = if (logBF) "log" else "linear"),
      export_name = export_bf
    ),
    BayesTools::bt_column_spec("BF_error", "error%(BF)", type = "percent")
  )
  if (densities) {
    df$prior_density <- column("prior_density")
    df$posterior_density <- column("posterior_density")
    col_specs <- c(col_specs, list(
      BayesTools::bt_column_spec("prior_density", "prior_density", type = "number"),
      BayesTools::bt_column_spec("posterior_density", "posterior_density", type = "number")
    ))
  }
  if (probabilities) {
    for (field in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      df[[field]] <- column(field)
      col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(field, field, type = "prob")
    }
  }
  if (methods) {
    df$method <- column("method", "")
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec("method", "method", type = "string")
  }

  n_rows <- nrow(df)
  row_ids <- paste0(id, ":", seq_len(n_rows))
  param_col <- column("parameter", "")
  rows_df <- data.frame(
    id = row_ids,
    component = rep(component, n_rows),
    parameter = param_col,
    label = as.character(seq_len(n_rows)),
    role = rep("hypothesis", n_rows),
    target = column("component", ""),
    stringsAsFactors = FALSE
  )

  cells_df <- if (n_rows) {
    data.frame(
      row_id = row_ids,
      column = rep("BF", n_rows),
      bound_operator = rep(NA_character_, n_rows),
      status = ifelse(is.na(df$BF), "unavailable", "ok"),
      reason = rep(NA_character_, n_rows),
      log_bf10 = raw_log_bf10,
      stringsAsFactors = FALSE
    )
  } else NULL

  dens_rows <- unname(lapply(tests, function(x) {
    d <- x$diagnostics
    if (is.data.frame(d)) as.data.frame(unclass(d), stringsAsFactors = FALSE, check.names = FALSE) else NULL
  }))
  dens_diag <- do.call(rbind, Filter(Negate(is.null), dens_rows))
  if (is.data.frame(dens_diag)) rownames(dens_diag) <- NULL

  fn_list <- list()
  if (conditional && n_rows) {
    fn_texts <- vapply(tests, function(test) {
      if (is.null(test$event)) return("")
      text <- if (!is.null(test$condition_text) && nzchar(test$condition_text)) {
        test$condition_text
      } else if (length(test$groups) == 1L) {
        "its inclusion"
      } else {
        "inclusion of at least one of the contributing terms"
      }
      sprintf("%s: conditional on %s (posterior probability %.3f).",
              paste(test$groups, collapse = ", "), text, mean(test$event))
    }, "", USE.NAMES = FALSE)
    for (k in which(nzchar(fn_texts))) {
      fn_list[[length(fn_list) + 1L]] <- list(text = fn_texts[k], row_ids = row_ids[k])
    }
  }
  warn_notes <- .format_hypothesis_notes(df, dens_rows, row_ids = row_ids)

  BayesTools::bt_table(
    id = id,
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = title,
    component = component,
    cells = cells_df,
    footnotes = fn_list,
    warnings = warn_notes,
    metadata = list(
      show_row_names = FALSE,
      bf_label = export_bf,
      raw_log_BF = raw_log_bf10,
      raw_BF = exp(raw_log_bf10),
      density_rows = dens_rows,
      density_diagnostics = dens_diag
    )
  )
}

`$.BayesTools_hypothesis_BF` <- function(x, name) {
  if (inherits(x, "bt_table_set")) {
    if (name %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
      return(.subset2(x, name))
    }
    tbls <- .subset2(x, "tables")
    if (identical(name, "pairwise")) return(tbls[["hypothesis/pairwise"]])
    if (name %in% names(tbls)) return(tbls[[name]])
    main <- tbls[["hypothesis"]]
    if (!is.null(main)) return(`[[`(main, name))
    return(NULL)
  }
  NextMethod("$")
}

`[[.BayesTools_hypothesis_BF` <- function(x, i, ...) {
  if (inherits(x, "bt_table_set") && ...length() == 0L && is.character(i) && length(i) == 1L) {
    if (i %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
      return(.subset2(x, i))
    }
    tbls <- .subset2(x, "tables")
    if (identical(i, "pairwise")) return(tbls[["hypothesis/pairwise"]])
    if (i %in% names(tbls)) return(tbls[[i]])
    main <- tbls[["hypothesis"]]
    if (!is.null(main)) return(`[[`(main, i))
  }
  NextMethod("[[")
}

`[.BayesTools_hypothesis_BF` <- function(x, i, j, ..., drop = TRUE) {
  tbl <- if (inherits(x, "bt_table_set")) .subset2(x, "tables")[["hypothesis"]] else x
  n_args <- nargs() - !missing(drop)
  if (n_args == 2L && !missing(i)) {
    row_arg <- NULL
    col_arg <- i
    keep_table <- TRUE
  } else {
    row_arg <- if (missing(i)) NULL else i
    col_arg <- if (missing(j)) NULL else j
    keep_table <- is.null(col_arg) || !isTRUE(drop) || length(col_arg) > 1L
  }
  if (keep_table) {
    sub <- tryCatch(BayesTools::bt_table_subset(tbl, i = row_arg, j = col_arg),
                    BayesTools_table_error = function(e) NULL)
    if (!is.null(sub)) {
      class(sub) <- c("BayesTools_hypothesis_BF", "bt_table")
      return(sub)
    }
  }
  df <- .subset2(tbl, "data")
  rownames(df) <- make.unique(.subset2(tbl, "rows")$label)
  if (n_args == 2L && !missing(i)) return(df[i])
  if (missing(drop)) {
    if (missing(i) && missing(j)) return(df[, , drop = FALSE])
    if (missing(i)) return(df[, j])
    if (missing(j)) return(df[i, , drop = FALSE])
    return(df[i, j])
  }
  if (missing(i) && missing(j)) return(df[, , drop = drop])
  if (missing(i)) return(df[, j, drop = drop])
  if (missing(j)) return(df[i, , drop = drop])
  df[i, j, drop = drop]
}

as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL, optional = FALSE,
                                                   stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(stringsAsFactors, "stringsAsFactors")
  df <- NextMethod("as.data.frame")
  if (!optional) names(df) <- make.names(names(df), unique = TRUE)
  if (stringsAsFactors) {
    for (id in names(df)) if (is.character(df[[id]])) df[[id]] <- factor(df[[id]])
  }
  df
}

.format_hypothesis_notes <- function(raw, density_rows = NULL, row_ids = NULL) {
  n <- nrow(raw)
  if (n == 0L) return(list())
  known_prec <- c(
    "high error%(BF)", "low ESS", "largest contribution at least 20%",
    "fewer than 100 finite contributions", "check normalization stability",
    "marginal proposal used for an unidentified conditional fit",
    "precision target missed (extend MCMC sampling)",
    "precision target missed (increase density_control$samples)"
  )
  out <- list()
  has_pair_cols <- all(c("Alternative", "Null") %in% names(raw))
  has_err <- "BF_error" %in% names(raw)
  has_warn <- "warning" %in% names(raw)
  for (i in seq_len(n)) {
    rid <- if (!is.null(row_ids) && length(row_ids) >= i) row_ids[i] else character(0)
    comp <- if (has_pair_cols) paste(raw$Alternative[i], "vs", raw$Null[i]) else paste("Row", i)
    d_i <- if (is.list(density_rows) && length(density_rows) >= i) density_rows[[i]] else NULL
    has_ord <- is.data.frame(d_i) && nrow(d_i) > 0L
    row_prec <- character()
    row_other <- character()
    if (has_warn && !is.na(raw$warning[i]) && nzchar(raw$warning[i])) {
      parts <- trimws(strsplit(raw$warning[i], ";", fixed = TRUE)[[1L]])
      for (pt in parts) {
        if (!nzchar(pt)) next
        tokens <- trimws(strsplit(pt, ",", fixed = TRUE)[[1L]])
        if (all(tokens %in% known_prec)) {
          row_prec <- c(row_prec, tokens)
        } else {
          row_other <- c(row_other, pt)
        }
      }
    }
    if (has_err && is.finite(raw$BF_error[i]) && raw$BF_error[i] >= 5) {
      row_prec <- unique(c("high error%(BF)", row_prec))
    } else {
      row_prec <- unique(row_prec)
    }
    if (length(row_prec)) {
      all_used <- has_ord && "all_rows_used" %in% names(d_i) && isTRUE(all(d_i$all_rows_used))
      remedy <- if (has_ord && !all_used) {
        "Increase 'samples' in 'density_control' or draw more MCMC samples."
      } else {
        "Draw more MCMC samples for higher precision."
      }
      txt <- paste0("Note: Check precision for ", comp, " (", paste(row_prec, collapse = ", "), "). ", remedy)
      out[[length(out) + 1L]] <- list(
        text = txt,
        row_ids = rid,
        columns = if (length(rid)) "BF" else character(0)
      )
    }
    for (oth in unique(row_other)) {
      out[[length(out) + 1L]] <- list(text = oth, row_ids = rid, columns = character(0))
    }
  }
  out
}

print.BayesTools_hypothesis_BF <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = c("logBF", "BF01", "conditional"))
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  dots$na.print <- NULL
  cls <- if (inherits(x, "bt_table_set")) "bt_table_set" else "bt_table"
  printer <- utils::getS3method("print", cls)
  do.call(printer, c(list(x, digits = digits, scientific = scientific, na.print = na_str), dots))
  invisible(x)
}

hypothesis <- function(object, ...) UseMethod("hypothesis")
hypothesis.default <- function(object, hypothesis, ...) {
  .scalar_hypothesis(object, hypothesis, ...)
}

.scalar_hypothesis <- function(object, hypothesis, prior = NULL, parameter = NULL,
                               logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = "KDE",
                               include_densities = FALSE, include_probabilities = FALSE,
                               include_method = FALSE, include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (is.matrix(object) && ncol(object) == 1L) {
    if (is.null(parameter)) parameter <- colnames(object)
    object <- as.numeric(object)
  }
  if (!is.numeric(object) || !is.null(dim(object)) || length(object) < 2L || any(!is.finite(object)) ||
      !inherits(prior, "bt_law") || inherits(prior, "structured_law")) {
    .invalid("Supply numeric scalar posterior draws and a declared scalar prior.")
  }
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter) || !nzchar(parameter)) {
    .invalid("Name the scalar posterior using parameter.")
  }
  if (any(object < prior$lower | object > prior$upper)) .invalid("Posterior draws are outside the declared prior support.")
  method <- .density_method(density_method)
  if (!method %in% c("KDE", "normal")) .density_stop("Likelihood-aware density estimation needs a fitted model.", kind = "method")
  target <- structure(list(draws = matrix(object, ncol = 1L, dimnames = list(NULL, parameter)),
                           parameter = parameter, law = prior), class = "scalar_posterior")
  .hypothesis_table(target, hypothesis, FALSE, FALSE, logBF, BF01, method, NULL, "auto", parameter,
                    include_densities, include_probabilities, include_method, include_pairwise)
}
bf_hypothesis <- function(object, ...) hypothesis(object, ...)
BF_hypothesis <- function(object, ...) hypothesis(object, ...)

hypothesis.brma <- function(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
                            conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
                            density_method = "qCMDE", density_control = NULL, n_samples = 10000,
                            include_densities = FALSE, include_probabilities = FALSE, include_method = FALSE,
                            include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (!.positive(n_samples) || n_samples < 2 || n_samples != floor(n_samples) || n_samples > .Machine$integer.max) {
    .invalid("Use a whole number of at least two for 'n_samples'.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed)!=1L || !is.finite(seed) ||
                        seed<0 || seed!=floor(seed) || seed>.Machine$integer.max)) {
    .invalid("Supply a nonnegative integer for 'seed'.")
  }
  .hypothesis_table(object, hypothesis, standardized_coefficients, conditional, logBF, BF01,
                    density_method, density_control, component, NULL, include_densities,
                    include_probabilities, include_method, include_pairwise)
}

hypothesis.marginal_means.brma <- function(object, hypothesis, parameter = NULL, conditional = TRUE,
                                             logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = NULL,
                                             density_control = NULL, include_densities = FALSE,
                                             include_probabilities = FALSE, include_method = FALSE,
                                             include_pairwise = FALSE, ...) {
  .inference_context(object)
  .no_dots(...)
  if (is.null(density_method)) {
    density_method <- object$density_method
    if (is.null(density_control)) density_control <- object$density_control
  }
  .hypothesis_table(object, hypothesis, FALSE, conditional, logBF, BF01, density_method,
                    density_control, "mods", parameter, include_densities, include_probabilities,
                    include_method, include_pairwise)
}

# Priors on several single values have regions to compare, but no density.
# A test conditions on the inclusion of its target only.
.several_values <- function(a, ids, gate = NULL) {
  counts <- vapply(ids, function(id) {
    averaged <- .averages_spikes(a) || !a$fit$model$groups[[id]] %in% gate
    laws <- c(a$priors[id], if (averaged) a$nulls[id])
    laws <- unlist(lapply(laws, function(law) if (inherits(law, "bt_mixture")) law$laws else list(law)), recursive = FALSE)
    laws <- Filter(Negate(is.null), laws)
    if (!length(laws) || any(vapply(laws, function(law) law$distribution != "point", NA))) return(NA_integer_)
    length(unique(vapply(laws, function(law) law$lower, 0)))
  }, 0L)
  !anyNA(counts) && any(counts > 1L)
}

hypothesis_quantities <- function(object, ...) UseMethod("hypothesis_quantities")
hypothesis_quantities.brma <- function(object, transform_scaled = NULL, ...) {
  a <- .inference_context(object)
  .no_dots(...)
  if (is.null(transform_scaled)) transform_scaled <- TRUE
  standardized <- !.flag(transform_scaled, "transform_scaled")
  nonlinear <- !standardized && !is.null(a$scale) && any(.scale_origin(a$scale) != 0)
  random <- intersect(c("rho", a$mv$structure$cor_id), names(a$fit$model$priors))
  if (!standardized) random <- random[!vapply(random, function(id) .transformed_correlation(a, id), logical(1))]
  component_ids <- unlist(lapply(a$component_scale$roots, function(root) {
    unique(BayesTools::bt_term_label(sub("\\[[0-9]+\\]$", "", root$ids)))
  }), use.names = FALSE)
  scale_terms <- setdiff(unique(a$scale$terms), "intercept")
  loc_terms <- unique(a$design$terms)
  scalar_cat <- .scalar_catalog(a)
  regions_only <- "Only regions are available for a prior on single values."
  entries <- c(
    lapply(loc_terms, function(t) {
      al <- if (t == "intercept" && !a$has_mods) "mu"
      else if (t %in% c(scale_terms, random, scalar_cat)) paste0("(mu) ", t)
      else t
      list(term = t, alias = al, comp = "mods", scale = FALSE)
    }),
    if (!nonlinear && is.null(a$component_scale)) list(list(term = "tau", alias = "tau", comp = "auto", scale = FALSE)),
    lapply(random, function(t) list(term = t, alias = t, comp = "random", scale = FALSE)),
    lapply(component_ids, function(t) list(term = t, alias = t, comp = "scale", scale = TRUE)),
    lapply(scale_terms, function(t) {
      cand <- paste0("log_tau_", t)
      al <- if (cand %in% c(loc_terms, scale_terms)) paste0("scale:", t) else cand
      list(term = t, alias = al, comp = "scale", scale = TRUE)
    })
  )
  terms <- vapply(entries, function(e) e$alias, "", USE.NAMES = FALSE)
  result <- lapply(entries, function(entry) {
    term <- entry$term
    alias <- entry$alias
    scale <- entry$scale
    tau_unavail <- NULL
    if (identical(term, "tau") && !identical(entry$comp, "mods") && !is.null(.allocation_axis(a))) {
      tau_unavail <- tryCatch({
        .allocation_cases(a, .allocation_axis(a), "tau_total")
        NULL
      }, RoBMA_density_method_unavailable = function(e) conditionMessage(e))
    }
    if (!is.null(tau_unavail)) {
      return(data.frame(alias = alias, parameter = term, component = "random", term = term,
                        bracket = FALSE, point_test = FALSE, direction_test = FALSE,
                        contrast_test = NA, point_test_methods = "",
                        contrast_test_methods = NA_character_, reason = tau_unavail))
    }
    target <- .target(object, term, standardized, component = entry$comp)
    design <- if (!is.null(target$design)) target$design else if (scale) a$scale else a$design
    factors <- intersect(strsplit(target$term, ":", fixed = TRUE)[[1L]], names(design$levels))
    bracket <- length(factors) > 0L
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    map <- target$weights
    available <- vapply(seq_len(nrow(map)), function(i) {
      w <- .contrast_row(map, i)
      if (any(names(w)[w != 0] %in% names(target$dynamic))) return(FALSE)
      tryCatch({
        law <- BayesTools::bt_linear_probability(a$fit$model, w, 0, TRUE, target$gate)
        bounds <- BayesTools::bt_continuous_support(a$fit$model, w, TRUE, target$gate)
        all(!is.na(bounds)) && law$atom == 0
      }, error = function(e) FALSE)
    }, logical(1))
    point <- any(available) && (is.null(target$defined) || any(target$defined))
    ids <- colnames(map)[colSums(map != 0) > 0]
    regions <- !point && (is.null(target$defined) || any(target$defined)) && .several_values(a, ids, target$gate)
    names <- paste(methods, collapse = ", ")
    data.frame(alias = alias, parameter = if (term %in% c("tau", random) && !identical(entry$comp, "mods")) term else {
      if (term == "intercept" && !a$has_mods) "mu" else BayesTools::bt_term_id(target$term, design$prefix)
    }, component = target$component, term = target$term, bracket = bracket, point_test = point,
    direction_test = point || regions, contrast_test = if (bracket) point else NA,
    point_test_methods = if (point) names else "",
    contrast_test_methods = if (!bracket) NA_character_ else if (point) names else "",
    reason = if (point && !all(available)) {
      paste("Only available levels:", paste(rownames(map)[available], collapse = ", "))
    } else if (point) "" else if (regions) regions_only else if (!is.null(target$defined) && !any(target$defined)) {
      "The correlation is undefined in every retained state."
    } else "No supported atom-free conditional law.")
  })
  extra <- setdiff(.scalar_catalog(a), terms)
  for (name in extra) {
    t <- tryCatch(.scalar_target(a, name, standardized),
                  RoBMA_density_method_unavailable = function(e) NULL,
                  RoBMA_unavailable = function(e) NULL,
                  BayesTools_linear_target_unavailable = function(e) NULL)
    if (is.null(t)) next
    cont <- any(vapply(t$cases, function(s) {
      s$include && (!s$fixed || any(s$scale_shift$prior$sd > 0))
    }, logical(1)))
    counted <- Filter(function(s) s$include || .averages_spikes(a), t$cases)
    varies <- cont || length(unique(vapply(counted, function(s) s$shift, 0))) > 1L ||
      any(vapply(counted, function(s) length(unique(s$scale_shift$prior$mean)) > 1L, NA))
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    nested_nonbeta <- any(vapply(t$cases, function(s) {
      length(s$additional) > 0L && is.null(.extract_beta_shapes(c(list(s$split, s$secondary), s$additional)))
    }, logical(1)))
    if (any(vapply(t$cases, function(s) !is.null(s$exchange), logical(1)))) {
      methods <- c("KDE","normal")
    }
    point <- cont && !nested_nonbeta
    pub_name <- .component_coordinate(a$mv, name, public = TRUE)
    has_owner <- !is.null(.parse_parameter_ref(pub_name)$owner)
    selector <- if (t$component == "random" && has_owner) paste0("(mu) ", pub_name) else pub_name
    result[[length(result) + 1L]] <- data.frame(alias = pub_name, parameter = selector, component = t$component,
      term = pub_name, bracket = FALSE, point_test = point, direction_test = varies, contrast_test = NA,
      point_test_methods = if (point) paste(methods, collapse = ", ") else "",
      contrast_test_methods = NA_character_, reason = if (nested_nonbeta) "Only regions are available for this nested variance allocation." else if (cont) "" else if (varies) regions_only else "The quantity is fixed.")
  }
  do.call(rbind, result)
}
