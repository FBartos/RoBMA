# Typed parameter label representation, parser, and formatter shared across
# scalar target resolution, summary formatting, and plotting.
.label_strip_mu <- function(label) {
  if (length(label) == 1L && !is.na(label) && startsWith(label, "(mu) ")) {
    substring(label, 6L)
  } else {
    label
  }
}

.label_call_parts <- function(field) {
  pos <- regexpr("(", field, fixed = TRUE)
  if (pos > 1L && endsWith(field, ")")) {
    list(
      key = substr(field, 1L, pos - 1L),
      arg = substr(field, pos + 1L, nchar(field) - 1L)
    )
  } else {
    list(key = field, arg = NULL)
  }
}

.parameter_ref <- function(key, arg = NULL, owner = NULL, mu_prefix = FALSE, raw = NULL) {
  power <- if (key %in% c("tau2", "tau2_total", "tau2_common", "tau2_mult")) 2L else 1L
  family <- if (key == "tau2_prop") {
    "proportion"
  } else if (key %in% c("tau_mult", "tau2_mult")) {
    "multiplier"
  } else if (key == "rho_total") {
    "correlation_total"
  } else if (key == "rho") {
    "correlation"
  } else if (key %in% c("tau_total", "tau2_total", "tau_common", "tau2_common")) {
    "aggregate"
  } else if (key %in% c("tau", "tau2")) {
    "sd"
  } else if (key %in% c("PET", "PEESE", "omega", "bias")) {
    "bias"
  } else {
    "other"
  }
  field <- if (is.null(arg)) key else paste0(key, "(", arg, ")")
  structure(
    list(
      key = key,
      arg = arg,
      owner = owner,
      field = field,
      mu_prefix = isTRUE(mu_prefix),
      family = family,
      power = power,
      raw = raw
    ),
    class = "robma_parameter_ref"
  )
}

.parse_parameter_ref <- function(label, blocks = NULL) {
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    return(.parameter_ref("", raw = label))
  }
  mu_prefix <- startsWith(label, "(mu) ")
  plain <- if (mu_prefix) substring(label, 6L) else label
  owner <- NULL
  field <- plain
  matched_block <- FALSE
  if (length(blocks)) {
    for (j in order(nchar(blocks), decreasing = TRUE)) {
      # `region: rho` is a correlation, and the term `region:rho` is not.
      prefix <- paste0(blocks[j], ": ")
      if (startsWith(plain, prefix)) {
        owner <- blocks[j]
        field <- trimws(substring(plain, nchar(prefix) + 1L))
        matched_block <- TRUE
        break
      }
    }
  }
  if (!matched_block) {
    delim <- regexpr("[(\\[]", plain)
    head <- if (delim > 0L) substr(plain, 1L, delim - 1L) else plain
    colon <- regexpr(": ", head, fixed = TRUE)
    if (colon > 1L) {
      owner <- substr(plain, 1L, colon - 1L)
      field <- substring(plain, colon + 2L)
    }
  }
  parts <- .label_call_parts(field)
  .parameter_ref(
    key = parts$key, arg = parts$arg, owner = owner,
    mu_prefix = mu_prefix, raw = label
  )
}

.format_parameter_ref <- function(ref, include_owner = TRUE, include_mu = FALSE) {
  field <- if (is.null(ref$arg)) ref$key else paste0(ref$key, "(", ref$arg, ")")
  if (include_owner && !is.null(ref$owner)) field <- paste0(ref$owner, ": ", field)
  if (include_mu && isTRUE(ref$mu_prefix)) field <- paste0("(mu) ", field)
  field
}

.is_block_field <- function(ref) {
  if (is.null(ref$arg)) {
    ref$key %in% c("tau", "tau2", "tau_common", "tau2_common", "rho")
  } else {
    ref$key %in% c("tau", "tau2", "tau_mult", "tau2_mult", "tau2_prop", "rho")
  }
}

.has_allocation_rho <- function(a) {
  if (is.null(a)) return(FALSE)
  priors <- if (!is.null(a$fit$model$priors)) a$fit$model$priors else a$priors
  isTRUE("rho" %in% names(priors))
}

.has_random_rho <- function(a) {
  if (is.null(a)) return(FALSE)
  .has_allocation_rho(a) || !is.null(a$mv$structure$cor_id)
}

# The names that can precede a quantity of a random effect: those of its block,
# of a nested parent, of a scale component and of a variance allocation.
.random_owners <- function(a) {
  if (!length(a$mv$blocks)) return(character())
  keys <- names(a$mv$blocks)
  splits <- lapply(unlist(unname(a$mv$component_plan$paths), recursive = FALSE), `[[`, "name")
  unique(c(keys, .component_labels(a$mv, keys), .canonical_parent_names(a$mv),
           vapply(a$component_scale$roots, function(root) .scale_root_label(a, root), ""),
           unlist(splits), unlist(lapply(a$mv$components, `[[`, "allocation_name"))))
}

# The quantities of random effects that a statement contains, as printed or with
# their group, as `tau(x | study)`. In arithmetic, `study: tau(x)` would lose the
# space after the name, and the bar of the group is no operator.
.random_labels <- function(text, a) {
  owners <- .random_owners(a)
  owners <- gsub("([][{}()+*^$|\\\\?.#-])", "\\\\\\1", owners[order(-nchar(owners))])
  if (!length(owners)) return(character())
  quantity <- "(?:tau2?(?:_prop|_mult|_common|_total)?|rho(?:_total)?)"
  arguments <- "(\\((?:[^()]++|(?1))*\\))"
  owned <- paste0("(?:", paste(owners, collapse = "|"), "): ", quantity, arguments, "?(?![[:alnum:]_.(])")
  grouped <- paste0("(?<![[:alnum:]_.])", quantity, arguments)
  found <- function(pattern) unlist(regmatches(text, gregexpr(pattern, text, perl = TRUE)))
  unique(c(found(owned), grep("|", found(grouped), fixed = TRUE, value = TRUE)))
}

.random_coordinate <- function(parameter, a) {
  if (!is.null(a$budget) && parameter %in% c("total_heterogeneity", "R2")) return(TRUE)
  ref <- .parse_parameter_ref(parameter, blocks = .random_owners(a))
  if (!is.null(ref$arg)) {
    return(ref$key %in% c("tau", "tau2", "tau_prop", "tau2_prop", "tau_mult", "tau2_mult", "rho", "rho_total"))
  }
  if (!is.null(ref$owner)) {
    return(ref$key %in% c("tau_total", "tau2_total", "tau_common", "tau2_common", "rho"))
  }
  ref$key %in% c("tau_total", "tau_common", "tau2_total", "tau2_common", "tau2")
}
