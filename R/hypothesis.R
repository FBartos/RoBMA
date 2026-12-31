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
    b$offset <- BayesTools::bt_add_constants(b$offset, a$offset)
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- BayesTools::bt_add_constants(a$offset, b$offset)
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("These targets use different coordinate systems.")
  a$offset <- BayesTools::bt_add_constants(a$offset, b$offset)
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
# 'row' is the marginal mean that "." refers to
.affine <- function(text, object, standardized, component, row = NULL) {
  label <- function(name) {
    item <- if (name == "." && !is.null(row)) row else .operand(object, name, standardized, component)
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
    text <- BayesTools::bt_quote_labels(text, c(.statement_names(object), .random_labels(text, context)))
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
          out_val <- BayesTools::bt_on_bounds(.scalar_forward_value(raw_val, target), thresholds)
          mass <- mass + wt_vec[k] * BayesTools::bt_partition_cells(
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
      mass <- mass + wt_vec[k] * BayesTools::bt_partition_cells(bel_v, abv_v, atm_v)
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
  at_zero <- if (is.null(target$cases)) is.na(prior$density) && any(names(target$weights) %in% a$budget$ids) else {
    threshold == 0 && !isTRUE(target$logged) && any(vapply(target$cases, function(s) inherits(s$law, "budget_law") && s$law$id == a$budget$id, NA))
  }
  if (at_zero) {
    stop(errorCondition(paste("Parts of the total heterogeneity have no Bayes factor of a point at zero, because the total itself could be zero there.",
                              "Compare models with and without the term by BMA(), or test a region."),
      class = c("RoBMA_total_heterogeneity_point", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"), call = NULL))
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
  .check_point_null(a, target, z, threshold)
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
      BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate, at = threshold)
    }
    share <- mean(active)
    if (is.null(target$cases)) {
      # Only the part of the support around the point contributes.
      x <- BayesTools::bt_on_bounds(x, bounds)
      inside <- x >= bounds[1L] & x <= bounds[2L]
      if (sum(inside) < 2L) .density_stop("The posterior has no draws around the point.")
      share <- share * mean(inside)
      x <- x[inside]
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
    if (method == "normal" && null_at_boundary) {
      warnings <- c(warnings, paste0(
        "The normal approximation can be inaccurate at a limit of the parameter. ",
        if (inherits(a, "scalar_posterior")) "Use density_method = \"KDE\"." else "Use density_method = \"qCMDE\"."
      ))
    }
    if (method == "KDE" && (threshold < bounds[1L] || threshold > bounds[2L])) {
      .density_stop("The posterior density is unavailable at the point.")
    }
    log_density <- log(share) +
      BayesTools::bt_draws_log_density(x, threshold, method, if (method == "KDE") bounds else c(-Inf, Inf))
    if (!is.finite(log_density)) .density_stop("The posterior density is unavailable at the point.")
    density <- exp(log_density)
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

# The prior and the posterior of the contrasts for the tests of BayesTools
.hypothesis_source <- function(object, standardized, conditional, method, control, component, parameter, row = NULL) {
  a <- .inference_context(object)
  contrast <- function(left, right = NULL) {
    target <- .affine(left, object, standardized, component, row)
    label <- left
    if (!is.null(right)) {
      subtracted <- .affine(right, object, standardized, component, row)
      if (length(subtracted$weights)) label <- if (length(target$weights)) paste(left, "-", right) else right
      target <- .affine_sum(target, .affine_scale(subtracted, -1))
    }
    used <- names(target$weights)[target$weights != 0]
    if (length(target$dynamic)) {
      target$dynamic <- target$dynamic[names(target$dynamic) %in% used]
      .require_affine(target)
    }
    if (length(used) && !is.null(parameter) && !identical(parameter, target$term)) {
      .invalid("The hypothesis does not refer to the selected parameter.")
    }
    target$label <- label
    target
  }
  prior <- function(target, bounds, contrasts = NULL) {
    out <- .prior_partition_masses(a, target, bounds, conditional, separate_atoms = !is.null(contrasts),
                                   eval_weights = if (is.null(target$cases)) lapply(contrasts, `[[`, "weights"))
    if (!is.null(contrasts) && !is.null(target$cases)) out$atoms <- lapply(out$atoms, function(atom) {
      list(probability = atom$probability, values = vapply(contrasts, function(x) .scalar_forward_value(atom$raw_value, x), 0))
    })
    out
  }
  draws <- function(target, bounds) {
    z <- .project_target(a, target, conditional)
    list(values = z$values, atom = z$atom, event = z$event, groups = z$contributors[[1L]])
  }
  point <- function(target, at, label) {
    result <- .point_evidence(a, target, at, conditional, method, control, label)
    c(result, list(groups = result$contributors, method = method))
  }
  BayesTools::bt_hypothesis_source(contrast, prior, draws, point, a$chain, .statement_names(object))
}

.run_hypothesis <- function(statement, source, pairwise = FALSE) {
  tryCatch(BayesTools::bt_hypothesis(statement, source, pairwise), BayesTools_hypothesis_statement = function(e) {
    stop(errorCondition(conditionMessage(e), class = unique(c("RoBMA_input_error", "RoBMA_error", setdiff(class(e), c("error", "condition")))), call = NULL))
  })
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
  source <- .hypothesis_source(object, standardized, conditional, method, control, component, parameter)
  run <- function(statement) .run_hypothesis(statement, source, pairwise)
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
  collect <- function(part) do.call(c, unname(lapply(batches, "[[", part)))
  BayesTools::bt_hypothesis_table(collect("tests"), collect("pairs"), conditional, logBF, BF01,
                                  densities, probabilities, methods)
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
                            density_method = RoBMA.get_option("default_density_method.hypothesis"),
                            density_control = NULL, n_samples = 10000,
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
    density_method <- object$test$density_method
    if (is.null(density_control)) density_control <- object$test$density_control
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
    if (identical(term, "tau") && !identical(entry$comp, "mods") && is.null(a$component_scale) &&
        !is.null(.allocation_axis(a))) {
      tau_unavail <- tryCatch({
        .allocation_cases(a, .allocation_axis(a), "tau_total")
        NULL
      }, RoBMA_density_method_unavailable = function(e) conditionMessage(e), RoBMA_unavailable = function(e) NULL)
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
        bounds <- BayesTools::bt_continuous_support(a$fit$model, w, TRUE, target$gate, connected = FALSE)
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
    improper <- any(vapply(t$cases, function(s) s$include && .improper_law(s$law), NA))
    varies <- cont || length(unique(vapply(counted, function(s) s$shift, 0))) > 1L ||
      any(vapply(counted, function(s) length(unique(s$scale_shift$prior$mean)) > 1L, NA))
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    nested_nonbeta <- any(vapply(t$cases, function(s) {
      length(s$additional) > 0L && is.null(.extract_beta_shapes(c(list(s$split, s$secondary), s$additional)))
    }, logical(1)))
    if (any(vapply(t$cases, function(s) !is.null(s$exchange), logical(1)))) {
      methods <- c("KDE","normal")
    }
    cont <- cont && !improper
    varies <- varies && !improper
    point <- cont && !nested_nonbeta
    pub_name <- .component_coordinate(a$mv, name, public = TRUE)
    has_owner <- !is.null(.parse_parameter_ref(pub_name)$owner)
    selector <- if (t$component == "random" && has_owner) paste0("(mu) ", pub_name) else pub_name
    result[[length(result) + 1L]] <- data.frame(alias = pub_name, parameter = selector, component = t$component,
      term = pub_name, bracket = FALSE, point_test = point, direction_test = varies, contrast_test = NA,
      point_test_methods = if (point) paste(methods, collapse = ", ") else "",
      contrast_test_methods = NA_character_, reason = if (improper) "The prior is improper." else if (nested_nonbeta) "Only regions are available for this nested variance allocation." else if (cont) "" else if (varies) regions_only else "The quantity is fixed.")
  }
  do.call(rbind, result)
}
