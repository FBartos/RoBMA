.parse_prior_level <- function(label) {
  if (grepl("^[^][]+\\[[^][]+\\]$", label)) {
    return(list(name = sub("\\[.*$", "", label),
                level = sub("^dif: ", "", sub("^[^[]+\\[([^]]+)\\]$", "\\1", label))))
  }
  if (grepl("[", label, fixed = TRUE)) {
    parts <- BayesTools::bt_tokens(label, ":")$terms
    if (length(parts) > 1L && all(grepl("^[^][]+(\\[[^][]+\\])?$", parts))) {
      axes <- sub("\\[.*$", "", parts)
      has_sel <- grepl("[", parts, fixed = TRUE)
      sel_vals <- sub("^dif: ", "", sub("^[^[]+\\[([^]]+)\\]$", "\\1", parts[has_sel]))
      sel_axes <- sub("^(mu_|scale:|log_tau_)", "", axes[has_sel])
      lvl <- if (length(sel_axes) > 1L) paste(paste0(sel_axes, "=", sel_vals), collapse = ",") else sel_vals
      return(list(name = paste(axes, collapse = ":"), level = lvl))
    }
  }
  list(name = label, level = NULL)
}

# Resolve public selectors before preparing plot data or printed laws.
.prior_selector <- function(parameter, parameter_mods, parameter_scale, component) {
  if (!is.character(component) || length(component) != 1L ||
      !component %in% c("auto", "mods", "location", "scale", "bias", "random")) {
    .invalid("Choose a prior component.")
  }
  if (component == "location") component <- "mods"
  if (!is.null(parameter_mods) || !is.null(parameter_scale)) {
    if (!is.null(parameter) || (!is.null(parameter_mods) && !is.null(parameter_scale))) {
      .invalid("Select a prior only once.")
    }
    target <- if (!is.null(parameter_mods)) "mods" else "scale"
    if (!component %in% c("auto", target)) {
      stop(errorCondition("The selected parameter and component do not agree.",
                          class = c("RoBMA_component_mismatch", "RoBMA_error"), call = NULL))
    }
    component <- target
    parameter <- if (target == "mods") parameter_mods else parameter_scale
  }
  if (!is.null(parameter) && (!is.character(parameter) || !length(parameter) ||
                             anyNA(parameter) || any(!nzchar(parameter)) || anyDuplicated(parameter))) {
    .invalid("Supply distinct nonempty parameter names.")
  }
  list(parameter = parameter, component = component)
}

.prior_request <- function(object, parameter, component, standardized, conditional) {
  if (inherits(object, "bt_law")) {
    if (inherits(object, "bt_mixture")) {
      components <- BayesTools::bt_components(list(object))
      return(list(prior = lapply(components, function(part) {
        .prior_component(part$laws[[1L]], part$probability)
      })))
    }
    if (!is.null(object$factor_law)) return(list(prior = list(.prior_component(object$factor_law))))
    if (inherits(object, "structured_law") || inherits(object, "bt_dirichlet")) {
      .unsupported("An unbound structured prior display")
    }
    return(list(prior = list(.prior_component(object))))
  }
  if (inherits(object, "bias_mechanism")) {
    if (object$kind == "selection") {
      return(.prior_weights(list(branches = list(object), kind = "selection",
                                 prior = 1, map = list(seq_len(length(object$steps) + 1L))),
                            local = TRUE))
    }
    if (object$kind == "none") .unsupported("A standalone null mechanism density")
    return(setNames(list(list(.prior_component(object$law))), object$kind))
  }
  a <- .analysis(object, allow_prior = TRUE)
  if (.averages_spikes(a)) conditional <- FALSE
  if (is.null(parameter)) parameter <- if (component == "scale") "tau" else "mu"
  if (length(parameter) != 1L) .invalid("Select one prior for a single panel.")
  if (identical(parameter, "random") &&
      (component == "random" || (component == "auto" && !"random" %in% c(a$design$terms, a$scale$terms)))) {
    .invalid("Cannot plot the full random-effect specification; select an individual random-effect quantity or use print_prior(x, parameter = 'random').")
  }
  if (component %in% c("random", "auto") && is.null(.scale_reference(a, parameter))) {
    parameter <- .component_coordinate(a$mv, parameter)
  }

  # Intercepts on the scale predictor have a positive SD law. They are
  # distinct from the Normal laws on its log-scale slopes.
  if (component %in% c("random", "auto")) {
    field <- sub("^\\(mu\\) ", "", parameter)
    if ((field %in% names(.allocation_axis(a)$selectors) || field %in% names(.component_fields(a))) &&
        grepl(": ", field, fixed = TRUE)) {
      parts <- .allocation_prior_cases(a, field, conditional, standardized)
      return(setNames(list(parts), field))
    }
    block <- .block_label(a, parameter)
    if (!is.null(block) && !block$field %in% c("tau","tau2","tau_common","tau2_common")) {
      parts <- .block_prior(a, block, standardized, conditional)
      if (!is.null(parts)) return(setNames(list(parts), paste0(block$key, ": ", block$field)))
    }
  }
  if (isTRUE(a$component_scale$explicit) && component %in% c("scale", "random", "auto")) {
    parts <- .axis_prior(a, parameter, standardized)
    if (!is.null(parts)) return(parts)
  }
  if (!is.null(a$component_scale) && component %in% c("scale", "random", "auto")) {
    if (parameter %in% c("tau", "heterogeneity", "exp(intercept)", "log_tau_intercept")) {
      .invalid("Select a component scale by its fitted name.")
    }
    keys <- names(a$mv$blocks)
    coordinate <- .component_coordinate(a$mv, parameter)
    if (.names_coefficient(a, coordinate)) .unsupported("The prior of a random-coefficient SD with a block scale")
    if (length(keys) == 1L && coordinate %in% c("tau_common", "tau2_common")) coordinate <- paste0(keys, ": ", coordinate)
    block <- .block_label(a, coordinate)
    if (coordinate %in% paste0("tau2(", keys, ")") || !is.null(block) && block$field %in% c("tau2", "tau2_common")) {
      sd <- if (is.null(block)) sub("^tau2", "tau", coordinate) else paste0(block$key, ": tau")
      return(setNames(lapply(.prior_request(object, sd, component, standardized, conditional), .square_sd), parameter))
    }
    label <- if (!is.null(block) && block$field %in% c("tau", "tau_common")) paste0("tau(", block$key, ")") else parameter
    target <- .scale_reference(a, label)
    if (!is.null(target)) {
      d <- target$root$design
      if (target$term == "intercept") {
        id <- if (isTRUE(target$logged)) "log_tau_intercept" else "tau"
        return(setNames(list(.scale_prior(a, id, standardized, conditional, target$root)), target$key))
      }
      W <- .term_matrix(a, target$term, standardized, d = d)[, -1L, drop = FALSE]
      rownames(W) <- paste0(target$root$label, ": ", rownames(W))
      return(.linear_prior(a, W, paste0(target$root$prefix, target$term), conditional))
    }
    if (startsWith(label, "tau(")) {
      block <- match(label, paste0("tau(", names(a$mv$blocks), ")"))
      if (!is.na(block)) {
        root <- a$component_scale$roots[[a$component_scale$block_root[block]]]
        if (length(root$ids)) .unsupported("The prior of a varying block SD")
        total <- .scale_prior(a, "tau", standardized, conditional, root)
        if (length(root$blocks) == 1L) return(setNames(list(total), label))
        if (!standardized) .unsupported("A shifted log scale with nested variance allocation")
        fraction <- .path_fraction(a$mv$component_plan$paths[[block]])
        return(setNames(list(.allocated_sd(total, fraction)), label))
      }
    }
  }
  if (parameter == "weightfunction") parameter <- "omega"
  if (parameter %in% c("tau", "heterogeneity", "log_tau_intercept", "exp(intercept)")) {
    if (!component %in% c("auto", "scale", "random")) .invalid("Heterogeneity is not a location term.")
    label <- if (parameter == "heterogeneity") "tau" else parameter
    return(setNames(list(.scale_prior(a, label, standardized, conditional)), label))
  }
  if (component %in% c("random", "auto") &&
      (component == "random" || !parameter %in% c(a$design$terms, a$scale$terms)) &&
      (startsWith(parameter, "tau") || startsWith(parameter, "rho") || parameter == "correlation" || grepl(": tau2?$", parameter))) {
    label <- sub("^(.*): (tau2?)$", "\\2(\\1)", parameter)
    if (label != parameter && .names_coefficient(a, label)) label <- sub("\\(.*", "_common", label)
    parts <- .random_prior(a, label, standardized, conditional)
    if (!is.null(parts)) return(setNames(list(parts), label))
  }
  parsed_sel <- .parse_prior_level(parameter)
  if (component == "auto") {
    in_scale <- parsed_sel$name %in% a$scale$terms
    in_location <- parsed_sel$name %in% a$design$terms
    if (in_scale && in_location) .invalid("The prior belongs to both location and scale. Set component explicitly.")
    component <- if (in_location) "mods" else
      if (in_scale || parsed_sel$name %in% a$scale$ids) "scale" else
      if (parameter %in% c("PET","PEESE","omega","bias")) "bias" else "auto"
  }
  if (component == "bias") {
    b <- a$bias
    if (is.null(b)) .invalid("The model has no publication bias component.")
    if (parameter == "omega") return(.prior_weights(b, !a$averaged, conditional))
    if (parameter == "bias") return(b$branches)
    if (!parameter %in% c("PET","PEESE") || !parameter %in% b$kind) {
      .invalid("The requested publication bias mechanism is absent.")
    }
    keep <- if (conditional) which(b$kind == parameter) else seq_along(b$kind)
    masses <- b$prior[keep] / sum(b$prior[keep])
    laws <- lapply(seq_along(keep), function(i) {
      j <- keep[i]
      law <- if (b$kind[j] == parameter) b$branches[[j]]$law else prior("point", list(0))
      .prior_component(law, masses[i])
    })
    return(setNames(list(laws), parameter))
  }
  if (component == "scale") {
    if (is.null(a$scale)) .invalid("This model has no scale regression.")
    term <- if (parsed_sel$name %in% a$scale$terms) parsed_sel$name else
      if (parsed_sel$name %in% a$scale$ids) a$scale$terms[match(parsed_sel$name, a$scale$ids)] else parsed_sel$name
    if (!term %in% a$scale$terms) .invalid("Unknown scale prior term.")
    if (term == "intercept") return(.prior_request(object, "tau", component, standardized, conditional))
    W <- .term_matrix(list(design = a$scale, has_mods = TRUE), term, standardized,
                      keep_reference = !is.null(parsed_sel$level))
    if (!is.null(parsed_sel$level)) {
      matcher <- .level_selector(term, parsed_sel$level, rownames(W))
      W <- W[matcher, , drop = FALSE]
    }
    W <- W[, colnames(W) != "log_tau_intercept", drop = FALSE]
    return(.linear_prior(a, W, paste0("scale:", term), conditional))
  }
  if (parameter %in% c("pi", "phi") && !is.null(a$midpoint) && component == "auto" &&
      identical(parameter, if (a$family == "binomial") "pi" else "phi")) {
    return(setNames(list(list(.prior_component(a$midpoint))), parameter))
  }
  if (component != "mods" && parameter %in% names(a$priors) && !parameter %in% a$design$ids) {
    return(setNames(list(.coordinate_prior(a, parameter, conditional)), parameter))
  }
  if (component == "random") .invalid("Unknown random-effect prior.")
  if (!parsed_sel$name %in% a$design$terms && parsed_sel$name %in% a$design$ids) {
    parsed_sel$name <- a$design$terms[match(parsed_sel$name, a$design$ids)]
  }
  if (inherits(object, "marginal_means.brma")) {
    target <- .target(object, parsed_sel$name, standardized)
    W <- target$weights
    if (!is.null(parsed_sel$level)) {
      matcher <- .level_selector(target$term, parsed_sel$level, rownames(W))
      W <- W[matcher, , drop = FALSE]
    }
    return(.linear_prior(a, W, target$gate, conditional, target$dynamic))
  }
  term <- .term(a, parsed_sel$name)
  W <- .term_matrix(a, term, standardized, keep_reference = !is.null(parsed_sel$level))
  if (!is.null(parsed_sel$level)) {
    matcher <- .level_selector(term, parsed_sel$level, rownames(W))
    W <- W[matcher, , drop = FALSE]
  }
  mapped <- .map_contributions(a, W, term)
  .linear_prior(a, mapped$weights, term, conditional, mapped$dynamic)
}

.prior_bounds_of <- function(parts, convert, transform = "identity") {
  lows <- highs <- numeric(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[[i]]
    lo <- p$law$lower
    hi <- p$law$upper
    if (is.null(lo)) lo <- -Inf
    if (is.null(hi)) hi <- Inf
    ends <- p$multiplier * c(lo, hi)
    lo_m <- min(ends)
    hi_m <- max(ends)
    if (is.list(transform)) {
      mapped <- .transform_bounds_pair(lo_m, hi_m, transform$source, transform$to, transform$link)
    } else {
      mapped <- .transform_bounds_pair(lo_m, hi_m, NULL, NULL, transform)
    }
    lows[i] <- if (is.na(mapped[1L])) -Inf else mapped[1L]
    highs[i] <- if (is.na(mapped[2L])) Inf else mapped[2L]
  }
  c(min(lows), max(highs))
}

.prior_poles_of <- function(parts, label, convert) {
  rows <- list()
  for (p in parts) {
    mult <- p$multiplier
    if (inherits(p$law, "bt_law")) {
      lp <- BayesTools::bt_law_info(p$law)$poles
      if (is.data.frame(lp) && nrow(lp)) {
        for (k in seq_len(nrow(lp))) {
          px <- mult * lp$x[k]
          side <- lp$side[k]
          if (mult < 0 && side != "both") side <- if (side == "right") "left" else "right"
          tx <- tryCatch(convert(px)$value, error = function(e) NA_real_)
          if (length(tx) == 1L && is.finite(tx)) {
            rows[[length(rows) + 1L]] <- data.frame(
              group = label, x = tx, side = side, kind = lp$kind[k], stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    if (isTRUE(p$law$singular)) {
      tx <- tryCatch(convert(0)$value, error = function(e) NA_real_)
      if (length(tx) == 1L && is.finite(tx)) {
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = tx, side = "both", kind = "declared_pole", stringsAsFactors = FALSE
        )
      }
    }
    if (isTRUE(p$law$singular_upper) && is.finite(p$law$upper)) {
      px <- mult * p$law$upper
      tx <- tryCatch(convert(px)$value, error = function(e) NA_real_)
      if (length(tx) == 1L && is.finite(tx)) {
        side <- if (mult < 0) "right" else "left"
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = tx, side = side, kind = "declared_pole", stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$group, out$x, out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.prior_density_parts <- function(components, label, n, transform, window) {
  point <- vapply(components, function(part) part$law$distribution == "point", logical(1))
  spikes <- curves <- bounds <- NULL
  convert <- function(x) {
    if (is.list(transform)) {
      return(.effect_transform(x, transform$source, transform$to, transform$link, derivative = TRUE))
    }
    value <- switch(transform, identity = x, exp = exp(x), tanh = tanh(x))
    list(value = value, derivative = switch(transform, identity = 1, exp = value, tanh = 1 - value^2))
  }
  if (any(point)) {
    x <- vapply(components[point], function(p) p$multiplier * p$law$lower, 0)
    mass <- vapply(components[point], function(p) p$mass, 0)
    support <- unique(x)
    probability <- vapply(support, function(at) sum(mass[x == at]), 0)
    spikes <- data.frame(x = convert(support)$value, mass = probability, group = label)
  }
  if (any(!point)) {
    smooth <- components[!point]
    singular <- any(vapply(smooth, function(p) isTRUE(p$law$singular), logical(1)))
    n_req <- n
    if (singular && n %% 2L && (is.null(window) || (window[1L] <= 0 && window[2L] >= 0))) n <- n + 1L
    medians <- numeric()
    gap_pts <- numeric()
    if (!is.null(window)) {
      x <- seq(window[1L], window[2L], length.out = n)
    } else {
      ranges <- lapply(smooth, function(p) sort(p$multiplier * .curve_range(p$law)))
      lo <- min(vapply(ranges, `[`, 0, 1L))
      hi <- max(vapply(ranges, `[`, 0, 2L))
      k <- length(smooth)
      # Identify disjoint support gaps AND internal finite component boundaries
      # so bounded mixture components (e.g. Uniform(-0.001, 0.001) + Normal(0, 1))
      # render crisp steps without false trapezoidal mass.
      ord <- order(vapply(ranges, `[`, 0, 1L))
      cur_hi <- ranges[[ord[1L]]][2L]
      for (idx in ord[-1L]) {
        r <- ranges[[idx]]
        if (r[1L] > cur_hi) {
          g_lo <- cur_hi
          g_hi <- r[1L]
          delta <- min(1e-6 * (g_hi - g_lo), 1e-6 * max(1, abs(g_lo), abs(g_hi)))
          if (g_lo + delta < g_hi - delta) {
            gap_pts <- c(gap_pts, g_lo + delta, g_hi - delta)
          } else {
            gap_pts <- c(gap_pts, 0.5 * (g_lo + g_hi))
          }
        }
        if (r[2L] > cur_hi) cur_hi <- r[2L]
      }
      if (k > 1L) {
        for (j in seq_len(k)) {
          p_j <- smooth[[j]]
          if (!inherits(p_j$law, "bt_law")) next
          sup_j <- sort(p_j$multiplier * BayesTools::bt_law_info(p_j$law)$support)
          w_j <- diff(ranges[[j]])
          eps_b <- max(1e-9, 1e-6 * max(1e-6, w_j))
          if (is.finite(sup_j[1L]) && sup_j[1L] > lo && sup_j[1L] < hi) {
            gap_pts <- c(gap_pts, max(lo, sup_j[1L] - eps_b), min(hi, sup_j[1L] + eps_b))
          }
          if (is.finite(sup_j[2L]) && sup_j[2L] > lo && sup_j[2L] < hi) {
            gap_pts <- c(gap_pts, max(lo, sup_j[2L] - eps_b), min(hi, sup_j[2L] + eps_b))
          }
        }
      }
      heavy_or_concentrated <- vapply(seq_len(k), function(j) {
        p <- smooth[[j]]
        if (!inherits(p$law, "bt_law")) return(FALSE)
        if (p$law$distribution %in% c("cauchy", "t", "gamma", "invgamma", "lognormal", "moment", "invmoment")) {
          return(TRUE)
        }
        r <- ranges[[j]]
        w <- r[2L] - r[1L]
        if (!is.finite(w) || w <= 0) return(FALSE)
        qs <- tryCatch(sort(p$multiplier * BayesTools::bt_quantile(p$law, c(0.01, 0.99))),
                       error = function(e) numeric())
        length(qs) == 2L && all(is.finite(qs)) && (qs[2L] - qs[1L]) < 0.25 * w
      }, logical(1))
      medians <- unlist(lapply(smooth, function(p) {
        if (!inherits(p$law, "bt_law")) return(numeric())
        m <- tryCatch(BayesTools::bt_quantile(p$law, 0.5), error = function(e) NA_real_)
        m <- p$multiplier * m
        m[is.finite(m) & m >= lo & m <= hi]
      }), use.names = FALSE)
      if (k == 1L && !heavy_or_concentrated[1L]) {
        x <- seq(lo, hi, length.out = n)
      } else if (n < 3L * k) {
        anchors <- sort(unique(c(lo, hi, medians, gap_pts)))
        if (length(anchors) > n) {
          must_med <- sort(unique(medians))
          interior <- setdiff(must_med, c(lo, hi))
          keep_int <- if (n > 2L && length(interior)) {
            interior[unique(round(seq(1, length(interior), length.out = min(length(interior), n - 2L))))]
          } else numeric()
          anchors <- sort(unique(c(lo, hi, keep_int)))
        }
        n_lin <- max(0L, n - length(anchors))
        x <- if (n_lin > 0L) {
          sort(unique(c(anchors, seq(lo, hi, length.out = n_lin + 2L)[-c(1L, n_lin + 2L)])))
        } else anchors
      } else {
        n_grid <- max(2L * k, n - length(gap_pts))
        base_m <- n_grid %/% k
        extra_m <- n_grid %% k
        grid <- lapply(seq_len(k), function(j) {
          m_j <- base_m + if (j <= extra_m) 1L else 0L
          p <- smooth[[j]]
          r <- ranges[[j]]
          if (inherits(p$law, "bt_law") && m_j >= 3L) {
            med <- tryCatch(BayesTools::bt_quantile(p$law, 0.5), error = function(e) NA_real_)
            med <- p$multiplier * med
            med <- med[is.finite(med) & med >= r[1L] & med <= r[2L]]
            use_q <- heavy_or_concentrated[j] || k > 1L
            n_q <- if (use_q && m_j >= 4L) {
              q_frac <- if (heavy_or_concentrated[j]) 0.5 else 0.35
              min(max(1L, as.integer(floor(q_frac * (m_j - length(med))))), 250L)
            } else 0L
            n_lin <- max(2L, m_j - n_q - length(med))
            lin_pts <- seq(r[1L], r[2L], length.out = n_lin)
            q_pts <- if (n_q > 0L) {
              probs <- if (n_q == 1L) 0.5 else seq(0.01, 0.99, length.out = n_q)
              pts <- tryCatch(BayesTools::bt_quantile(p$law, probs), error = function(e) numeric())
              pts <- p$multiplier * pts
              pts[is.finite(pts) & pts >= r[1L] & pts <= r[2L]]
            } else numeric()
            sort(unique(c(lin_pts, med, q_pts)))
          } else {
            seq(r[1L], r[2L], length.out = m_j)
          }
        })
        x <- sort(unique(c(unlist(grid, use.names = FALSE), gap_pts)))
        # Reallocate budget freed by deduplication (e.g., identical component bounds).
        spare <- n - length(x)
        if (spare >= 2L) {
          fill <- seq(lo, hi, length.out = spare + 2L)[-c(1L, spare + 2L)]
          x <- sort(unique(c(x, fill)))
        }
      }
    }
    if (singular) x <- x[x != 0]
    omit_upper <- unlist(lapply(smooth, function(p) {
      if (isTRUE(p$law$singular_upper) && is.finite(p$law$upper)) p$multiplier * p$law$upper
    }), use.names = FALSE)
    if (length(omit_upper)) {
      keep_x <- vapply(x, function(v) all(abs(v - omit_upper) > 1e-15 * pmax(1, abs(omit_upper))), logical(1))
      x <- x[keep_x]
    }
    if (length(x) > n_req) {
      must <- if (is.null(window)) {
        unique(c(x[1L], x[length(x)], medians[medians %in% x], gap_pts[gap_pts %in% x]))
      } else {
        c(x[1L], x[length(x)])
      }
      if (length(must) > n_req) {
        must <- unique(c(x[1L], x[length(x)], medians[medians %in% x]))
      }
      if (length(must) > n_req) must <- c(x[1L], x[length(x)])
      other <- setdiff(x, must)
      take <- n_req - length(must)
      keep_other <- if (take > 0L && length(other)) {
        other[unique(round(seq(1, length(other), length.out = min(length(other), take))))]
      } else numeric()
      x <- sort(unique(c(must, keep_other)))
    }
    y <- numeric(length(x))
    keep_pt <- rep(TRUE, length(x))
    for (p in smooth) {
      at <- x / p$multiplier
      density <- tryCatch(.prior_pdf(p$law, at), BayesTools_linear_target_unavailable = function(e) {
        if (!is.null(window)) stop(e)
        vapply(at, function(v) {
          tryCatch(.prior_pdf(p$law, v), BayesTools_linear_target_unavailable = function(e2) NA_real_)
        }, numeric(1L))
      })
      if (anyNA(density)) {
        keep_pt <- keep_pt & !is.na(density)
        density[is.na(density)] <- 0
      }
      y <- y + p$mass * density / abs(p$multiplier)
    }
    if (!all(keep_pt)) {
      x <- x[keep_pt]
      y <- y[keep_pt]
    }
    if (is.null(window) && any(!is.finite(y)) && sum(is.finite(y)) >= 2L) {
      fin_y <- is.finite(y)
      x <- x[fin_y]
      y <- y[fin_y]
    }
    result <- convert(x)
    image <- result$value
    jacobian <- result$derivative
    if (any(!is.finite(image)) || any(!is.finite(y)) || any(jacobian <= 0)) {
      .plot_error("The requested prior grid is not finite. Supply a narrower prior_range.")
    }
    curves <- data.frame(x = image, y = y / jacobian, group = label)
    b <- .prior_bounds_of(smooth, convert, transform)
    bounds <- data.frame(group = label, lower = b[1L], upper = b[2L], stringsAsFactors = FALSE)
    poles <- .prior_poles_of(smooth, label, convert)
  } else {
    poles <- NULL
  }
  list(curves = curves, spikes = spikes, bounds = bounds, poles = poles)
}

.prior_record <- function(object, parameter, options) {
  analysis <- inherits(object, "brma")
  source <- if (analysis) .analysis(object, allow_prior = TRUE)$source
  if (analysis) {
    .plot_require(!anyDuplicated(names(options)), "Specify prior options only once.")
    select <- .prior_selector(parameter, options$parameter_mods, options$parameter_scale,
                              .chart_or(options$component, "auto"))
    parameter <- .chart_or(select$parameter, switch(select$component, scale = "tau", bias = "bias", "mu"))
    options$parameter_mods <- options$parameter_scale <- NULL
    options$component <- select$component
  }
  one <- function(id) {
    if (analysis && identical(id, "bias") && options$component %in% c("bias", "auto")) {
      a <- .analysis(object, allow_prior = TRUE)
      if (is.null(a$bias)) .invalid("The model has no publication bias component.")
      families <- c(if ("selection" %in% a$bias$kind) "omega",
                    if (any(a$bias$kind %in% c("PET","PEESE"))) "pet_peese")
      .plot_require(length(families) > 0L, "This model has no publication bias parameters.")
      # An averaged bias model can contain both a probability step function
      # and an effect-size shift. The two axes must never be merged.
      if (length(families) > 1L) {
        panels <- setNames(lapply(families, one), families)
        return(.plot_record(.chart_or(source, "prior"), "prior", families, list(panels = panels)))
      }
      id <- families[1L]
    }
    .plot_record(.chart_or(source, "prior"), "prior", id, .prior_panel(object, id, options))
  }
  if (length(parameter) <= 1L) return(one(parameter))
  .plot_require(analysis, "Select a single prior law.")
  panels <- setNames(lapply(parameter, one), parameter)
  .plot_record(.chart_or(source, "prior"), "prior", parameter, list(panels = panels))
}

.prior_panel <- function(object, parameter, options) {
  defaults <- list(conditional = FALSE, standardized_coefficients = TRUE, component = "auto",
                   n_points = 1000L, prior_range = NULL, transform = NULL, output_measure = NULL,
                   transformation = NULL, rescale_p_values = TRUE, par_name = NULL)
  if (length(options)) {
    if (is.null(names(options)) || anyDuplicated(names(options)) ||
        !all(names(options) %in% names(defaults))) .plot_error("Unknown or duplicate prior option.")
    defaults[names(options)] <- options
  }
  opts <- defaults
  .plot_flag(opts$conditional, "conditional")
  .plot_flag(opts$standardized_coefficients, "standardized_coefficients")
  .plot_flag(opts$rescale_p_values, "rescale_p_values")
  if (!is.null(opts$output_measure) && (!inherits(object, "brma") ||
      (!is.null(parameter) && !parameter %in% c("mu", "effect", "intercept", "mu_intercept")))) {
    .invalid("A measurement conversion requires the location intercept of an analysis.")
  }
  if (!is.null(opts$transform) && !is.null(opts$transformation)) .invalid("Select a single transformation.")
  transform <- if (is.null(opts$transform)) opts$transformation else opts$transform
  if (is.null(transform)) transform <- "identity"
  if (is.character(transform)) transform <- tolower(transform)
  .plot_choice(transform, c("identity", "exp", "tanh"), "transform")
  if (!is.null(opts$output_measure)) {
    if (transform == "tanh") .invalid("Specify either output_measure or a tanh transformation.")
    measure <- .analysis(object, allow_prior = TRUE)$measure
    transform <- list(source = measure, to = opts$output_measure, link = transform)
  }
  n <- opts$n_points
  .plot_require(.positive(n) && n == floor(n) && n >= 2L, "Supply at least two prior grid points.")
  limits <- opts$prior_range
  if (!is.null(limits)) {
    .plot_require(is.numeric(limits) && length(limits) == 2L && all(is.finite(limits)) &&
                  diff(limits) > 0, "Use an increasing, finite prior display range.")
  }
  if (identical(parameter, "pet_peese") && opts$component %in% c("bias", "auto")) {
    a <- .analysis(object, allow_prior = TRUE)
    .plot_require(any(a$bias$kind %in% c("PET","PEESE")), "The model has no PET or PEESE terms.")
    .plot_require(identical(transform, "identity"), "Plot the PET-PEESE shift in the fitted effect units.")
    if (is.null(limits)) limits <- c(0,1)
    .plot_require(limits[1L] >= 0, "Standard errors must be nonnegative.")
    return(.bias_prior_curve(a, seq(limits[1L], limits[2L], length.out = n), NULL,
                             shift_only = TRUE, conditional = opts$conditional))
  }
  selected <- .prior_selector(parameter, NULL, NULL, opts$component)
  parts <- .prior_request(object, selected$parameter, selected$component,
                          opts$standardized_coefficients, opts$conditional)
  if (inherits(parts, "bias_prior_band")) {
    if (!identical(transform, "identity") || !is.null(limits)) .unsupported("Transforming a weightfunction")
    cuts <- parts$cuts
    ticks <- if (opts$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       parts$bins[rep(seq_len(nrow(parts$bins)), each = 2L), , drop = FALSE])
    return(list(cuts = cuts, ticks = ticks, line = line, studies = NULL))
  }
  if (is.null(names(parts))) .unsupported("An aggregate bias prior density. Select omega, PET or PEESE")
  labels <- names(parts)
  if (!is.null(opts$par_name)) {
    .plot_require(is.character(opts$par_name) && length(opts$par_name) == length(parts) &&
                  !anyNA(opts$par_name) && all(nzchar(opts$par_name)) && !anyDuplicated(opts$par_name),
                  "Supply one unique label per prior curve.")
    labels <- opts$par_name
  }
  layers <- lapply(seq_along(parts), function(i) {
    .prior_density_parts(parts[[i]], labels[i], n, transform, limits)
  })
  curves <- do.call(rbind, lapply(layers, "[[", "curves"))
  spikes <- do.call(rbind, lapply(layers, "[[", "spikes"))
  bounds <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "bounds")))
  poles <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "poles")))
  ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
    max(curves$y) / max(spikes$mass)
  } else 1
  if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
  display <- NULL
  if (length(parts) == 1L) {
    if (!identical(transform, "identity")) {
      nm <- if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "Value" else labels[1L]
      tag <- if (is.list(transform)) {
        if (!is.null(transform$link) && !identical(transform$link, "identity")) {
          paste0(transform$to, ", ", transform$link)
        } else transform$to
      } else transform
      display <- list(text = paste0(nm, " (", tag, ")"))
    } else {
      comps <- parts[[1L]]
      if (length(comps) == 1L && comps[[1L]]$multiplier == 1 && inherits(comps[[1L]]$law, "bt_law") &&
          !inherits(comps[[1L]]$law, c("bt_mixture", "bt_correlation", "structured_law", "bt_dirichlet"))) {
        law <- comps[[1L]]$law
        info <- BayesTools::bt_law_info(law, digits = 2L, show_contrast = FALSE)
        trunc <- isTRUE(info$truncated)
        display <- list(
          name = if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "" else labels[1L],
          family = info$family_label,
          params = info$params_text,
          truncated = trunc,
          lower = if (trunc) info$lower_text else "",
          upper = if (trunc) info$upper_text else "",
          lower_inf = trunc && is.infinite(info$support[1L]),
          upper_inf = trunc && is.infinite(info$support[2L]),
          lower_neg = trunc && is.infinite(info$support[1L]) && info$support[1L] < 0
        )
      } else {
        text <- vapply(comps, function(p) {
          factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, 2L), " * ") else ""
          mass <- if (p$mass != 1) paste0("(", .fmt_prior_num(p$mass, 2L), ") ") else ""
          paste0(mass, factor, .prior_label(p$law, 2L))
        }, "")
        nm <- if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "" else labels[1L]
        display <- list(text = if (nzchar(nm)) paste0(nm, " ~ ", paste(text, collapse = " + ")) else paste(text, collapse = " + "))
      }
    }
  }
  out <- list(labels = labels, curves = curves, spikes = spikes, ratio = ratio,
              conditional = opts$conditional && !(inherits(object, "brma") && .averages_spikes(.analysis(object, allow_prior = TRUE))))
  if (!is.null(bounds)) out$bounds <- bounds
  if (!is.null(poles) && nrow(poles)) out$poles <- poles
  if (!is.null(display)) out$display <- display
  out
}

.validate_prior_panel <- function(payload) {
  finite <- function(x) is.numeric(x) && !is.object(x) && is.null(dim(x)) && all(is.finite(x))
  if (!is.null(payload$line)) {
    line <- payload$line
    if (identical(payload$curve_type, "pet_peese")) {
      .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                    nrow(line) >= 2L && all(vapply(line, finite, logical(1))) &&
                    line$x[1L] >= 0 && all(diff(line$x) > 0) &&
                    all(line$low <= line$y & line$y <= line$high), "Invalid PET-PEESE prior curve.")
      return(invisible(NULL))
    }
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && all(line$low >= 0 & line$high >= line$low) &&
                  all(line$y >= 0) && finite(payload$cuts) && finite(payload$ticks) &&
                  length(payload$cuts) == length(payload$ticks) && length(payload$cuts) > 1L &&
                  all(diff(payload$cuts) > 0) && all(diff(payload$ticks) > 0) &&
                  identical(line$x, as.vector(rbind(payload$ticks[-length(payload$ticks)], payload$ticks[-1L]))),
                  "Invalid prior weightfunction band.")
    return(invisible(NULL))
  }
  .plot_require(is.character(payload$labels) && length(payload$labels) > 0L &&
                !anyNA(payload$labels) && !anyDuplicated(payload$labels) &&
                .positive(payload$ratio) && (!is.null(payload$curves) || !is.null(payload$spikes)),
                "Invalid prior groups or mass scale.")
  for (field in c("curves", "spikes")) {
    block <- payload[[field]]
    if (is.null(block)) next
    .plot_require(is.data.frame(block) && nrow(block) > 0L && finite(block$x) &&
                  finite(block$y) && all(block$y >= 0) && is.character(block$group) &&
                  all(block$group %in% payload$labels), "Invalid prior display coordinates.")
    if (field == "spikes") {
      .plot_require(finite(block$mass) && all(block$mass > 0) &&
                    all(tapply(block$mass, block$group, sum) <= 1 + 1e-12) &&
                    all(block$y == payload$ratio * block$mass), "Invalid prior point masses.")
    }
  }
  if (!is.null(payload$bounds)) {
    b <- payload$bounds
    .plot_require(is.data.frame(b) && identical(names(b), c("group", "lower", "upper")) &&
                  is.character(b$group) && is.numeric(b$lower) && is.numeric(b$upper) &&
                  !anyNA(b$group) && !anyNA(b$lower) && !anyNA(b$upper) &&
                  all(b$group %in% payload$labels) && all(b$lower <= b$upper),
                  "Invalid prior support bounds.")
  }
  invisible(NULL)
}

.prior_xlab_spec <- function(display, fallback) {
  if (is.null(display)) return(fallback)
  if (!is.null(display$text)) return(as.character(display$text)[1L])
  if (is.null(display$family)) return(fallback)
  qstr <- function(s) paste0('"', gsub('(["\\\\])', '\\\\\\1', s), '"')
  fam <- qstr(display$family)
  prm <- qstr(paste0("(", display$params, ")"))
  nm <- if (nzchar(display$name)) paste0(qstr(paste0(display$name, " ~ ")), " * ") else ""
  if (isTRUE(display$truncated)) {
    lo_expr <- if (isTRUE(display$lower_inf)) {
      if (isTRUE(display$lower_neg)) "-infinity" else "infinity"
    } else qstr(as.character(display$lower))
    hi_expr <- if (isTRUE(display$upper_inf)) "infinity" else qstr(as.character(display$upper))
    sub_expr <- paste0('"[" * ', lo_expr, ' * ", " * ', hi_expr, ' * "]"')
    txt <- paste0(nm, "italic(", fam, ") * ", prm, "[", sub_expr, "]")
  } else {
    txt <- paste0(nm, "italic(", fam, ") * ", prm)
  }
  list(text = txt, format = "plotmath")
}

.prior_xlab_expr <- function(display, fallback) {
  if (is.null(display)) return(fallback)
  if (!is.null(display$text)) return(display$text)
  if (is.null(display$family)) return(fallback)
  fam <- display$family
  prm <- paste0("(", display$params, ")")
  nm <- if (nzchar(display$name)) paste0(display$name, " ~ ") else ""
  if (isTRUE(display$truncated)) {
    lo_expr <- if (isTRUE(display$lower_inf)) {
      if (isTRUE(display$lower_neg)) quote(-infinity) else quote(infinity)
    } else display$lower
    hi_expr <- if (isTRUE(display$upper_inf)) quote(infinity) else display$upper
    sub_expr <- bquote("[" * .(lo_expr) * ", " * .(hi_expr) * "]")
    if (nzchar(nm)) {
      bquote(.(nm) * italic(.(fam)) * .(prm)[.(sub_expr)])
    } else {
      bquote(italic(.(fam)) * .(prm)[.(sub_expr)])
    }
  } else {
    if (nzchar(nm)) {
      bquote(.(nm) * italic(.(fam)) * .(prm))
    } else {
      bquote(italic(.(fam)) * .(prm))
    }
  }
}

.draw_prior_panel <- function(payload, plot_type, ..., main = NULL, xlab = NULL, ylab = NULL,
                              col = NULL, legend = NULL, xlim = NULL, ylim = NULL) {
  gg <- identical(plot_type, "ggplot")
  if (!is.null(payload$line)) {
    weights <- !identical(payload$curve_type, "pet_peese")
    if (!weights && is.null(ylab)) ylab <- "Effect-size shift"
    return(.draw_bias_panel(payload, weights, gg, col, main, xlab, ylab, xlim, ylim, ...))
  }
  if (is.null(xlab)) {
    fallback <- if (length(payload$labels) == 1L) payload$labels else "Value"
    xlab <- .prior_xlab_spec(payload$display, fallback)
  }
  if (is.null(ylab)) ylab <- if (is.null(payload$curves)) "Probability" else "Density"
  if (is.null(legend)) legend <- length(payload$labels) > 1L
  .plot_flag(legend, "legend")
  .draw_series(payload, FALSE, gg, legend, col, main, xlab, ylab, xlim, ylim, ...)
}

print_prior <- function(x, ...) UseMethod("print_prior")
plot_prior <- function(x, ...) UseMethod("plot_prior")

.prior_print_options <- function(options) {
  if (length(options) && (is.null(names(options)) || anyDuplicated(names(options)) ||
      !all(names(options) %in% c("silent", "digits")))) .unsupported("This prior display setting")
  silent <- .chart_or(options$silent, FALSE)
  .plot_flag(silent, "silent")
  digits <- .chart_or(options$digits, 2L)
  .chart_number(digits, "digits", 1, 22)
  .plot_require(digits == floor(digits), "Use a whole number of significant digits.")
  list(silent = silent, digits = digits)
}

.prior_label <- function(x, digits = 2L, show_contrast = TRUE) {
  if (inherits(x, "bias_mechanism")) {
    if (x$kind == "selection") {
      return(paste0(x$side, " weights: ", paste(.fmt_prior_num(x$steps, digits), collapse = ", ")))
    }
    return(if (x$kind == "none") "None" else paste0(x$kind, ": ", .law_label(x$law, digits = digits)))
  }
  if (!inherits(x, "bt_law") &&
      x$distribution %in% c("bt_linear", "integrated", "beta_product_scale", "scale_shift", "mapped", "product", "rotation", "direction")) {
    return(x$label)
  }
  if (inherits(x, "bt_law")) {
    return(BayesTools::bt_law_info(x, digits = as.integer(digits), show_contrast = show_contrast)$label)
  }
  .law_label(x, if (show_contrast) x$contrast else NULL, digits)
}

print_prior.bt_law <- function(x, ...) {
  settings <- .prior_print_options(list(...))
  if (!settings$silent) cat(.prior_label(x, settings$digits), "\n")
  invisible(x)
}

print_prior.bias_mechanism <- print_prior.bt_law

.print_measure <- function(parts, silent, digits = 2L) {
  if (inherits(parts, "bias_prior_band")) {
    if (!silent) print(data.frame(from = parts$cuts[-length(parts$cuts)],
                                  to = parts$cuts[-1L], parts$bins), row.names = FALSE, digits = digits)
    return(parts)
  }
  if (is.null(names(parts))) {
    if (!silent) for (x in parts) cat(.prior_label(x, digits), "\n")
    return(parts)
  }
  out <- lapply(names(parts), function(label) {
    terms <- parts[[label]]
    if (!silent) {
      show_contrast <- length(parts) == 1L && !grepl("[", label, fixed = TRUE)
      text <- vapply(terms, function(p) {
        factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, digits), " * ") else ""
        mass <- if (p$mass != 1) paste0("(", .fmt_prior_num(p$mass, digits), ") ") else ""
        paste0(mass, factor, .prior_label(p$law, digits, show_contrast = show_contrast))
      }, "")
      cat(label, ": ", paste(text, collapse = " + "), "\n", sep = "")
    }
    if (length(terms) == 1L && terms[[1L]]$multiplier == 1) return(terms[[1L]]$law)
    terms
  })
  if (length(out) == 1L) out[[1L]] else setNames(out, names(parts))
}

.is_random_spec_request <- function(a, term, owner) {
  identical(term, "random") &&
    (owner == "random" || (owner == "auto" && !"random" %in% c(a$design$terms, a$scale$terms)))
}

.print_prior_random <- function(a, standardized_coefficients, settings) {
  if (is.null(a$mv) || !length(a$mv$blocks)) {
    .invalid("The specified parameter 'random' is not available. The object does not contain random-effect priors.")
  }
  if (!standardized_coefficients) {
    scaled_block <- vapply(seq_along(a$mv$blocks), function(j) {
      plan <- .effect_plan(a, j)
      !is.null(plan) && plan$type %in% c("id", "diag", "us") &&
        !is.null(plan$design) && length(plan$design$center) > 0L
    }, logical(1))
    scaled_comp <- !is.null(a$component_scale) && any(vapply(a$component_scale$roots, function(root) {
      !is.null(root$design) && length(root$design$center) > 0L
    }, logical(1)))
    scaled_global <- !is.null(a$scale) && length(a$scale$center) > 0L
    if (any(scaled_block) || scaled_comp || scaled_global) {
      .invalid(paste0(
        "The random-effect specification records priors on the fitted predictor scale. ",
        "Select an individual random-effect quantity for its original-scale prior, ",
        "or use 'standardized_coefficients = TRUE' for the specification."
      ))
    }
  }
  digits <- settings$digits
  fmt_parts <- function(parts) {
    text <- vapply(parts, function(p) {
      factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, digits), " * ") else ""
      mass <- if (p$mass != 1) paste0("(", .fmt_prior_num(p$mass, digits), ") ") else ""
      paste0(mass, factor, .prior_label(p$law, digits))
    }, "")
    paste(text, collapse = " + ")
  }
  fmt_id <- function(id) fmt_parts(.coordinate_prior(a, id))
  fmt_num <- function(v) paste(.fmt_prior_num(v, digits), collapse = ", ")
  sigma_name <- function(lbl) {
    if (grepl("^[A-Za-z][A-Za-z0-9_]*$", lbl)) paste0("sigma_", lbl) else paste0("sigma[", lbl, "]")
  }
  fmt_cov_lines <- function(plan, indent, anchor = "sigma_common", include_alloc = TRUE) {
    out <- character()
    if (is.null(plan)) return(out)
    q <- length(.sd_labels(plan))
    if (include_alloc && is.null(plan$axis_ids) && q > 1L && plan$type %in% c("us", "diag", "hcs", "har")) {
      alpha <- c(
        vapply(seq_len(q - 1L), function(k) plan$laws[[paste0("share", k)]]$parameters$alpha, 0),
        plan$laws[[paste0("share", q - 1L)]]$parameters$beta
      )
      mult <- plan$variance_multiplier
      mult_str <- if (!is.null(mult) && mult != 1) paste0(.fmt_prior_num(mult, digits), " * ") else ""
      out <- c(out, paste0(indent, "w ~ Dirichlet(", fmt_num(alpha), ")"))
      lbls <- .sd_labels(plan)
      for (k in seq_len(q)) {
        out <- c(out, paste0(indent, sigma_name(lbls[k]), " = ", anchor, " * sqrt(", mult_str, "w[", k, "])"))
      }
    }
    if (!is.null(plan$cor_id)) {
      out <- c(out, paste0(indent, "cor ~ ", .prior_label(plan$laws[[plan$cor_id]], digits)))
    } else if (!is.null(plan$lkj_eta)) {
      lead <- if (!is.null(plan$native_plan)) plan$native_plan$leading else 1L
      if (lead > 1L && length(plan$units)) {
        id_units <- vapply(Filter(function(u) length(u$columns) > 1L, plan$units), "[[", "", "label")
        out <- c(out, paste0(
          indent, "R ~ LKJ-vine(eta = ", .fmt_prior_num(plan$lkj_eta, digits),
          ", fixed identity block on ", paste(id_units, collapse = ", "),
          " [dim ", lead, "])"
        ))
      } else {
        out <- c(out, paste0(indent, "R ~ LKJ(eta = ", .fmt_prior_num(plan$lkj_eta, digits), ")"))
      }
    }
    out
  }

  keys <- names(a$mv$blocks)
  lines <- "random:"
  if (!is.null(a$component_scale)) {
    for (j in seq_along(a$component_scale$roots)) {
      root <- a$component_scale$roots[[j]]
      if (isTRUE(a$component_scale$explicit)) {
        plan <- .effect_plan(a, j)
        hdr <- if (!is.null(plan)) paste0("  block: ", root$label, " (", plan$type, ")") else paste0("  block: ", root$label)
        lines <- c(lines, hdr)
        if (length(root$axis_ids)) {
          lbls <- .sd_labels(plan)
          for (k in seq_along(root$axis_ids)) {
            lines <- c(lines, paste0("    ", sigma_name(lbls[k]), " ~ ", fmt_id(root$axis_ids[k])))
          }
          lines <- c(lines, fmt_cov_lines(plan, "    ", include_alloc = FALSE))
        } else {
          lines <- c(lines, paste0("    sigma ~ ", fmt_id(root$id)))
          lines <- c(lines, fmt_cov_lines(plan, "    ", include_alloc = FALSE))
        }
      } else {
        lines <- c(lines, paste0("  scale: ", root$label))
        lines <- c(lines, paste0("    sigma_intercept ~ ", fmt_id(root$id)))
        for (sid in root$ids) {
          lines <- c(lines, paste0("    ", sid, " ~ ", fmt_id(sid)))
        }
        if (length(root$blocks) > 1L) {
          lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(rep(1, length(root$blocks))), ")"))
          for (k in seq_along(root$blocks)) {
            lines <- c(lines, paste0("    ", sigma_name(root$blocks[k]), " = sigma_total * sqrt(w[", k, "])"))
          }
        }
        for (bk in root$blocks) {
          plan <- .effect_plan(a, match(bk, keys))
          if (!is.null(plan)) {
            lines <- c(lines, paste0("    block: ", bk, " (", plan$type, ")"))
            lines <- c(lines, fmt_cov_lines(plan, "      ", anchor = sigma_name(bk)))
          }
        }
      }
    }
  } else if (length(keys) == 1L) {
    plan <- .effect_plan(a, 1L)
    hdr <- if (!is.null(plan)) paste0("  block: ", keys[1L], " (", plan$type, ")") else paste0("  block: ", keys[1L])
    lines <- c(lines, hdr)
    if (is.null(plan)) {
      lines <- c(lines, paste0("    ", sigma_name(keys[1L]), " ~ ", fmt_id("tau")))
    } else if (.mean_variance_anchor(a, 1L)) {
      aname <- if (!is.null(plan$allocation_name)) plan$allocation_name else keys[1L]
      anchor <- if (!is.null(plan$variance_multiplier) && plan$variance_multiplier == 1L) "sigma_total" else "sigma_common"
      lines <- c(lines, paste0("    allocation: ", aname))
      lines <- c(lines, paste0("      ", anchor, " ~ ", fmt_id("tau")))
      lines <- c(lines, fmt_cov_lines(plan, "      ", anchor = anchor))
    } else {
      lines <- c(lines, paste0("    sigma ~ ", fmt_id("tau")))
      lines <- c(lines, fmt_cov_lines(plan, "    ", include_alloc = FALSE))
    }
  } else if (length(keys) == 2L && is.null(a$mv$component_plan)) {
    lines <- c(lines, "  allocation: heterogeneity")
    lines <- c(lines, paste0("    sigma_total ~ ", fmt_id("tau")))
    rho_parts <- .coordinate_prior(a, "rho")
    if (length(rho_parts) == 1L && rho_parts[[1L]]$mass == 1 && rho_parts[[1L]]$multiplier == 1 &&
        identical(rho_parts[[1L]]$law$distribution, "beta") &&
        rho_parts[[1L]]$law$lower == 0 && rho_parts[[1L]]$law$upper == 1) {
      alpha_vec <- c(rho_parts[[1L]]$law$parameters$beta, rho_parts[[1L]]$law$parameters$alpha)
      lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(alpha_vec), ")"))
    } else {
      lines <- c(lines, paste0("    w[2] ~ ", fmt_parts(rho_parts)))
      lines <- c(lines, "    w[1] = 1 - w[2]")
    }
    for (k in seq_len(2L)) {
      gate_note <- if (length(a$mv$switches) && keys[k] %in% names(a$mv$switches)) {
        paste0(" [inclusion: ", .fmt_prior_num(a$model$inclusion[[a$mv$switches[[keys[k]]]]], digits), "]")
      } else ""
      lines <- c(lines, paste0("    ", sigma_name(keys[k]), " = sigma_total * sqrt(w[", k, "])", gate_note))
    }
  } else {
    tree <- .allocation_axis(a)
    axes <- tree$axes
    skip_top <- length(axes) > 1L && length(axes[[1L]]$alpha) == 1L && !nzchar(axes[[1L]]$gates[1L])
    start_idx <- if (skip_top) 2L else 1L
    parent_ids <- unique(unlist(lapply(axes, function(ax) {
      if (length(ax$prefix)) ax$prefix[[length(ax$prefix)]]$id else integer()
    }), use.names = FALSE))
    skip_child <- rep(FALSE, length(axes))
    if (length(axes) > start_idx) {
      for (idx in seq.int(start_idx + 1L, length(axes))) {
        entry <- axes[[idx]]
        if (length(entry$alpha) == 1L && entry$multiplier == 1 && !nzchar(entry$gates[1L]) &&
            !idx %in% parent_ids && length(entry$prefix)) {
          parent_step <- entry$prefix[[length(entry$prefix)]]
          axes[[parent_step$id]]$labels[parent_step$index] <- entry$labels[1L]
          skip_child[idx] <- TRUE
        }
      }
    }
    for (idx in seq.int(start_idx, length(axes))) {
      if (skip_child[idx]) next
      entry <- axes[[idx]]
      is_root <- (idx == start_idx)
      aname <- if (is_root && skip_top) "heterogeneity" else
        if (!is.null(entry$name)) entry$name else if (is_root) "heterogeneity" else entry$id
      anchor <- if (entry$multiplier == 1) "sigma_total" else "sigma_common"
      lines <- c(lines, paste0("  allocation: ", aname))
      if (is_root) {
        lines <- c(lines, paste0("    ", anchor, " ~ ", fmt_id("tau")))
      } else {
        parent_step <- entry$prefix[[length(entry$prefix)]]
        parent_lbl <- axes[[parent_step$id]]$labels[parent_step$index]
        lines <- c(lines, paste0("    ", anchor, " = ", sigma_name(parent_lbl)))
      }
      lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(entry$alpha), ")"))
      mult_str <- if (entry$multiplier != 1) paste0(.fmt_prior_num(entry$multiplier, digits), " * ") else ""
      for (k in seq_along(entry$labels)) {
        gate_note <- if (nzchar(entry$gates[k])) {
          paste0(" [inclusion: ", .fmt_prior_num(a$model$inclusion[[entry$gates[k]]], digits), "]")
        } else ""
        lines <- c(lines, paste0("    ", sigma_name(entry$labels[k]), " = ", anchor,
                                 " * sqrt(", mult_str, "w[", k, "])", gate_note))
      }
    }
    for (j in seq_along(keys)) {
      plan <- .effect_plan(a, j)
      if (!is.null(plan)) {
        lines <- c(lines, paste0("  block: ", keys[j], " (", plan$type, ")"))
        lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = sigma_name(keys[j])))
      }
    }
  }
  if (!settings$silent) cat(paste(lines, collapse = "\n"), "\n", sep = "")
  structure(list(lines = lines, blocks = keys), class = "bt_random_prior_summary")
}

print_prior.brma <- function(x, parameter, parameter_mods, parameter_scale, component = "auto",
                             ..., standardized_coefficients = TRUE) {
  a <- .analysis(x, allow_prior = TRUE)
  settings <- .prior_print_options(list(...))
  .flag(standardized_coefficients, "standardized_coefficients")
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  if (is.null(select$parameter)) {
    location <- unique(a$design$terms)
    location[location == "intercept"] <- "mu"
    scales <- setdiff(unique(a$scale$terms), "intercept")
    requests <- setNames(as.list(location), location)
    consumed <- c(a$design$ids, a$scale$ids, "tau")
    if (is.null(a$component_scale)) {
      requests$tau <- "tau"
      if (length(scales)) {
        requests <- c(requests, setNames(as.list(scales), paste0("scale:", scales)))
      }
    } else if (isTRUE(a$component_scale$explicit)) {
      for (j in seq_along(a$component_scale$roots)) {
        root <- a$component_scale$roots[[j]]
        plan <- .effect_plan(a, j)
        if (length(root$axis_ids)) {
          prefix <- if (length(a$mv$blocks) == 1L) "" else paste0(root$label, ": ")
          labels <- .axis_prior_labels(plan, prefix)
          for (label in labels) requests[[label]] <- label
          consumed <- c(consumed, unname(a$mv$component_plan$ids[[j]]))
        } else {
          label <- paste0("tau(", root$label, ")")
          requests[[label]] <- label
          consumed <- c(consumed, root$id)
        }
      }
    } else for (root in a$component_scale$roots) {
      consumed <- c(consumed, root$id, root$ids)
      requests[[paste0("scale:", root$id)]] <- root$id
      for (key in unique(root$groups)) requests[[key]] <- key
    }
    for (id in setdiff(names(a$priors), consumed)) requests[[id]] <- id
    if (!is.null(a$midpoint)) {
      id <- if (a$family == "binomial") "pi" else "phi"
      requests[[id]] <- id
    }
    if (!is.null(a$bias)) requests$bias <- "bias"
    fields <- names(requests)
    owner <- ifelse(startsWith(fields, "scale:") | fields == "tau", "scale",
                    ifelse(fields %in% location, "mods", ifelse(fields == "bias", "bias", "auto")))
    if (isTRUE(a$component_scale$explicit)) owner[owner == "auto"] <- "random"
    if (select$component != "auto") {
      use <- owner == select$component
      requests <- requests[use]
      owner <- owner[use]
      if (!length(requests)) .invalid("No priors in this component.")
    }
  } else {
    requests <- setNames(as.list(select$parameter), select$parameter)
    owner <- rep(select$component, length(requests))
  }
  out <- lapply(seq_along(requests), function(i) {
    term <- requests[[i]]
    if (.is_random_spec_request(a, term, owner[i])) {
      return(.print_prior_random(a, standardized_coefficients, settings))
    }
    design <- if (owner[i] == "scale") a$scale else a$design
    if (standardized_coefficients && term %in% design$terms) {
      id <- design$ids[match(term, design$terms)]
      if (inherits(a$priors[[id]], "structured_law")) {
        return(.print_measure(setNames(list(.coordinate_prior(a, id)), term), settings$silent, settings$digits))
      }
    }
    parts <- .prior_request(x, term, owner[i], standardized_coefficients, FALSE)
    .print_measure(parts, settings$silent, settings$digits)
  })
  if (length(out) == 1L && !is.null(select$parameter)) return(invisible(out[[1L]]))
  invisible(setNames(out, names(requests)))
}

print.only_priors.brma <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}

plot.only_priors.brma <- function(x, ...) plot_prior(x, ...)

.plot_prior_request <- function(x, parameter, plot_type, ..., component = "auto",
                                standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                                transformation = NULL, n_points = 1000L, prior_range = NULL, par_name = NULL,
                                rescale_p_values = TRUE, conditional = FALSE, as_data = FALSE) {
  data <- prepare_plot(x, "prior", parameter = parameter, component = component, conditional = conditional,
                       standardized_coefficients = standardized_coefficients, output_measure = output_measure,
                       transform = transform, transformation = transformation,
                       n_points = n_points, prior_range = prior_range, par_name = par_name,
                       rescale_p_values = rescale_p_values)
  if (.flag(as_data,"as_data")) {
    if (!is.null(data$payload$panels)) return(lapply(data$payload$panels, "[[", "payload"))
    return(data$payload)
  }
  draw_plot(data, plot_type, ...)
}

plot_prior.bt_law <- function(x, plot_type = "base", ...) .plot_prior_request(x, NULL, plot_type, ...)
plot_prior.bias_mechanism <- plot_prior.bt_law

plot_prior.brma <- function(x, parameter = "mu", parameter_mods, parameter_scale,
                            standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                            plot_type = "base", component = "auto", ...) {
  .analysis(x, allow_prior = TRUE)
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  ids <- select$parameter
  if (is.null(ids)) ids <- switch(select$component, scale = "tau", bias = "bias", "mu")
  render <- function(id) .plot_prior_request(x, id, plot_type, ..., component = select$component,
    standardized_coefficients = standardized_coefficients, output_measure = output_measure, transform = transform)
  if (length(ids) == 1L) return(render(ids))
  result <- setNames(lapply(ids, render), ids)
  if (plot_type == "base") return(invisible(result))
  BayesTools::bt_plot_collection(result, ids = ids)
}

plot.bias_mechanism <- function(x, ...) plot_prior(x, ...)
lines.bias_mechanism <- function(x, ...) plot_prior(x, ..., add = TRUE)
print.bias_mechanism <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}
