# Exact floating-point expansion sum of products sum(ws * xs) using
# Veltkamp-Dekker TwoProd and Shewchuk Grow-Expansion + Compress. Returns
# the compressed non-overlapping expansion (leading double last).
.exact_sum_prods_exp <- function(ws, xs) {
  split_c <- 134217729
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  for (i in seq_along(ws)) {
    wi <- unname(ws[i])
    xi <- unname(xs[i])
    if (wi == 0 || xi == 0) next
    p <- wi * xi
    cw <- split_c * wi
    wh <- cw - (cw - wi)
    wl <- wi - wh
    cx <- split_c * xi
    xh <- cx - (cx - xi)
    xl <- xi - xh
    ep <- ((wh * xh - p) + wh * xl + wl * xh) + wl * xl
    if (!is.finite(ep)) ep <- 0
    e <- grow(e, ep)
    e <- grow(e, p)
  }
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  nz <- e != 0
  if (!any(nz)) return(0)
  e[nz]
}

.exact_sum_prods <- function(ws, xs) {
  e <- .exact_sum_prods_exp(ws, xs)
  e[length(e)]
}

.exact_sum_prods_dd <- function(ws, xs) {
  e <- .exact_sum_prods_exp(ws, xs)
  k <- length(e)
  c(e[k], if (k > 1L) e[k - 1L] else 0)
}

.exp_scale <- function(e, mult) {
  if (mult == 0 || (length(e) == 1L && e[1L] == 0)) return(0)
  if (mult == 1) return(e)
  if (mult == -1) return(-e)
  .exact_sum_prods_exp(e, rep(mult, length(e)))
}

.exp_add <- function(e1, e2) {
  if (length(e1) == 1L && e1[1L] == 0) return(e2)
  if (length(e2) == 1L && e2[1L] == 0) return(e1)
  if (length(e1) == 1L && length(e2) == 1L) {
    s <- e1 + e2
    bv <- s - e1
    err <- (e1 - (s - bv)) + (e2 - bv)
    if (!is.finite(err)) err <- 0
    return(if (err == 0) s else c(err, s))
  }
  vals <- c(e1, e2)
  .exact_sum_prods_exp(rep(1, length(vals)), vals)
}

.exp_add_cancel <- function(e1, e2) {
  s1 <- e1[length(e1)]
  s2 <- e2[length(e2)]
  e <- .exp_add(e1, e2)
  s <- e[length(e)]
  if (s1 != 0 && s2 != 0 && sign(s1) != sign(s2) &&
      abs(s) <= 4 * .Machine$double.eps * max(abs(s1), abs(s2))) {
    return(0)
  }
  e
}

.exp_lead <- function(exp_list) {
  setNames(vapply(exp_list, function(e) e[length(e)], numeric(1)), names(exp_list))
}

.exp_err <- function(exp_list) {
  setNames(vapply(exp_list, function(e) if (length(e) > 1L) e[length(e) - 1L] else 0, numeric(1)), names(exp_list))
}

.target_weight_exp <- function(target, idx = NULL) {
  we <- target$weight_exp
  if (is.null(we)) {
    w <- target$weights
    if (!is.null(idx)) return(unname(w[idx]))
    return(setNames(lapply(unname(w), function(v) v), names(w)))
  }
  if (!is.null(idx)) return(we[[idx]])
  we
}

.has_weight_err <- function(target) {
  !is.null(target$weights_err) && any(target$weights_err != 0)
}

.target_weight_err_arg <- function(target) {
  if (!.has_weight_err(target)) return(NULL)
  we <- target$weight_exp
  if (!is.null(we) && any(lengths(we) > 2L)) {
    return(lapply(we, function(e) if (length(e) > 1L) e[-length(e)] else numeric(0)))
  }
  target$weights_err
}

.negate_target <- function(target) {
  target$weights <- -target$weights
  if (!is.null(target$weights_err)) target$weights_err <- -target$weights_err
  if (!is.null(target$weight_exp)) target$weight_exp <- lapply(target$weight_exp, `-`)
  if (!is.null(target$declared_exp)) target$declared_exp <- lapply(target$declared_exp, `-`)
  target
}

.offset_parts <- function(x) {
  if (!is.null(x$offset_w)) {
    keep <- x$offset_w != 0 & x$offset_x != 0
    return(list(w = unname(as.numeric(x$offset_w[keep])), x = unname(as.numeric(x$offset_x[keep]))))
  }
  val <- if (is.null(x$offset)) 0 else x$offset
  if (val == 0) list(w = numeric(0), x = numeric(0)) else list(w = 1, x = unname(as.numeric(val)))
}

.offset_parts_norm <- function(offset) {
  if (is.null(offset)) return(list(w = numeric(0), x = numeric(0)))
  if (is.list(offset) && all(c("w", "x") %in% names(offset))) {
    keep <- offset$w != 0 & offset$x != 0
    return(list(w = unname(as.numeric(offset$w[keep])), x = unname(as.numeric(offset$x[keep]))))
  }
  keep <- offset != 0
  list(w = rep(1, sum(keep)), x = unname(as.numeric(offset[keep])))
}

# Order-independent compressed Shewchuk expansion sum of IEEE-754 doubles
# matching BayesTools internal .exact_sum_terms() for structural-atom projections.
.exact_sum_terms <- function(vals) {
  vals <- unname(vals[vals != 0])
  n <- length(vals)
  if (n == 0L) return(0)
  if (n == 1L) return(vals[1L])
  if (n == 2L) return(vals[1L] + vals[2L])
  grow <- function(exp_vec, b) {
    if (b == 0) return(exp_vec)
    n_e <- length(exp_vec)
    if (n_e == 0L) return(b)
    q <- b
    out <- numeric(n_e + 1L)
    k <- 0L
    for (i in seq_len(n_e)) {
      a <- exp_vec[i]
      s <- q + a
      bv <- s - q
      err <- (q - (s - bv)) + (a - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        k <- k + 1L
        out[k] <- err
      }
      q <- s
    }
    if (q != 0 || k == 0L) {
      k <- k + 1L
      out[k] <- q
    }
    out[seq_len(k)]
  }
  e <- numeric(0)
  for (v in vals) e <- grow(e, v)
  if (!length(e)) return(0)
  if (length(e) > 1L) {
    q <- e[length(e)]
    top <- numeric(length(e))
    b_idx <- length(e)
    for (i in seq.int(length(e) - 1L, 1L, by = -1L)) {
      s <- q + e[i]
      bv <- s - q
      err <- (q - (s - bv)) + (e[i] - bv)
      if (!is.finite(err)) err <- 0
      if (err != 0) {
        top[b_idx] <- s
        b_idx <- b_idx - 1L
        q <- err
      } else {
        q <- s
      }
    }
    top[b_idx] <- q
    e2 <- top[b_idx:length(e)]
    k <- 0L
    out <- numeric(length(e2))
    q <- e2[1L]
    if (length(e2) > 1L) {
      for (i in 2L:length(e2)) {
        s <- q + e2[i]
        bv <- s - q
        err <- (q - (s - bv)) + (e2[i] - bv)
        if (!is.finite(err)) err <- 0
        if (err != 0) {
          k <- k + 1L
          out[k] <- err
        }
        q <- s
      }
    }
    k <- k + 1L
    out[k] <- q
    e <- out[seq_len(k)]
  }
  e[length(e)]
}

.offset_value <- function(off) {
  off <- .offset_parts_norm(off)
  if (!length(off$w)) return(0)
  .exact_sum_terms(off$w * off$x)
}

# Add exact offset terms to a vector of scalar projections using the same
# exact-expansion sum of IEEE-754 products as BayesTools::bt_project().
.add_const_offset <- function(values, off) {
  off <- .offset_parts_norm(off)
  if (!length(off$w)) return(as.numeric(values))
  off_p <- off$w * off$x
  if (length(off_p) == 1L) return(as.numeric(values) + off_p[1L])
  vapply(as.numeric(values), function(v) .exact_sum_terms(c(v, off_p)), numeric(1))
}

# Exact comparison of two canonical boundaries b1, b2:
# sign((at1 - sum(w1 * x1)) / piv1 - (at2 - sum(w2 * x2)) / piv2).
# Supports exact expansion pivots (piv_exp) and rescales by exact powers of 2
# with TwoProd splitting so triple products never lose precision, overflow, or underflow.
.exact_boundary_cmp <- function(b1, b2) {
  p1_exp <- if (!is.null(b1$piv_exp)) unname(b1$piv_exp) else unname(b1$piv)
  p2_exp <- if (!is.null(b2$piv_exp)) unname(b2$piv_exp) else unname(b2$piv)
  s1 <- sign(p1_exp[length(p1_exp)])
  s2 <- sign(p2_exp[length(p2_exp)])
  p1_abs <- s1 * p1_exp
  p2_abs <- s2 * p2_exp
  ep <- floor(log2(max(p1_abs[length(p1_abs)], p2_abs[length(p2_abs)])))
  sp <- 2^(-ep)
  p1s <- p1_abs * sp
  p2s <- p2_abs * sp
  o1 <- .offset_parts_norm(b1$offset)
  o2 <- .offset_parts_norm(b2$offset)
  all_vals <- abs(c(b1$at, b2$at, o1$w * o1$x, o2$w * o2$x))
  all_vals <- all_vals[is.finite(all_vals) & all_vals > 0]
  sv <- if (length(all_vals)) 2^(-floor(log2(max(all_vals)))) else 1
  split_c <- 134217729
  ws <- c(s1 * p2s, -s2 * p1s)
  xs <- c(rep(b1$at * sv, length(p2s)), rep(b2$at * sv, length(p1s)))
  add_scaled <- function(mult_vec, ow, ox) {
    if (!length(ow)) return(NULL)
    for (ak in mult_vec) {
      if (ak == 0) next
      for (k in seq_along(ow)) {
        bk <- ow[k]
        # Scale bk and xk cleanly so ak * bk cannot overflow/underflow before TwoProd.
        eb <- if (bk != 0) floor(log2(abs(bk))) else 0
        bks <- bk * 2^(-eb)
        xks <- ox[k] * (sv * 2^eb)
        prod_ab <- ak * bks
        ca <- split_c * ak; ah <- ca - (ca - ak); al <- ak - ah
        cb <- split_c * bks; bh <- cb - (cb - bks); bl <- bks - bh
        ep_ab <- ((ah * bh - prod_ab) + ah * bl + al * bh) + al * bl
        if (!is.finite(ep_ab)) ep_ab <- 0
        ws <<- c(ws, prod_ab, ep_ab)
        xs <<- c(xs, xks, xks)
      }
    }
  }
  add_scaled(-s1 * p2s, o1$w, o1$x)
  add_scaled(s2 * p1s, o2$w, o2$x)
  .exact_sum_prods(ws, xs)
}

# Exact decimal rational arithmetic (base 2^24 limbs + power-of-10 exponent)
# for exact declared target-direction equivalence across factored, distributed,
# and decimal-equivalent affine expressions.
.bi_trim <- function(a) {
  k <- length(a)
  while (k > 1L && a[k] == 0) k <- k - 1L
  a[seq_len(k)]
}

.bi_cmp <- function(a, b) {
  a <- .bi_trim(a); b <- .bi_trim(b)
  if (length(a) != length(b)) return(if (length(a) > length(b)) 1L else -1L)
  for (i in seq.int(length(a), 1L, by = -1L)) {
    if (a[i] != b[i]) return(if (a[i] > b[i]) 1L else -1L)
  }
  0L
}

.bi_add <- function(a, b) {
  B <- 16777216
  n <- max(length(a), length(b))
  out <- numeric(n + 1L)
  carry <- 0
  for (i in seq_len(n)) {
    s <- (if (i <= length(a)) a[i] else 0) + (if (i <= length(b)) b[i] else 0) + carry
    if (s >= B) {
      out[i] <- s - B
      carry <- 1
    } else {
      out[i] <- s
      carry <- 0
    }
  }
  out[n + 1L] <- carry
  .bi_trim(out)
}

.bi_sub <- function(a, b) {
  B <- 16777216
  n <- length(a)
  out <- numeric(n)
  borrow <- 0
  for (i in seq_len(n)) {
    d <- a[i] - (if (i <= length(b)) b[i] else 0) - borrow
    if (d < 0) {
      out[i] <- d + B
      borrow <- 1
    } else {
      out[i] <- d
      borrow <- 0
    }
  }
  .bi_trim(out)
}

.bi_mul <- function(a, b) {
  a <- .bi_trim(a); b <- .bi_trim(b)
  if ((length(a) == 1L && a[1L] == 0) || (length(b) == 1L && b[1L] == 0)) return(0)
  B <- 16777216
  na <- length(a); nb <- length(b)
  out <- numeric(na + nb)
  for (i in seq_len(na)) {
    ai <- a[i]
    if (ai == 0) next
    carry <- 0
    for (j in seq_len(nb)) {
      k <- i + j - 1L
      p <- ai * b[j] + out[k] + carry
      carry <- floor(p / B)
      out[k] <- p - carry * B
    }
    out[i + nb] <- out[i + nb] + carry
  }
  .bi_trim(out)
}

.bi_mul_small <- function(a, m) {
  if (m == 0 || (length(a) == 1L && a[1L] == 0)) return(0)
  if (m == 1) return(a)
  B <- 16777216
  out <- numeric(length(a) + 1L)
  carry <- 0
  for (i in seq_along(a)) {
    p <- a[i] * m + carry
    carry <- floor(p / B)
    out[i] <- p - carry * B
  }
  out[length(a) + 1L] <- carry
  .bi_trim(out)
}

.bi_div_small <- function(a, m) {
  B <- 16777216
  n <- length(a)
  q <- numeric(n)
  rem <- 0
  for (i in seq.int(n, 1L, by = -1L)) {
    cur <- rem * B + a[i]
    qi <- floor(cur / m)
    q[i] <- qi
    rem <- cur - qi * m
  }
  list(q = .bi_trim(q), r = rem)
}

.bi_mul_pow10 <- function(a, k) {
  if (k <= 0L || (length(a) == 1L && a[1L] == 0)) return(a)
  while (k >= 6L) {
    a <- .bi_mul_small(a, 1000000)
    k <- k - 6L
  }
  if (k > 0L) a <- .bi_mul_small(a, 10^k)
  a
}

.rat_zero <- function() list(s = 0L, n = 0, d = 1, e = 0L)

.rat_norm <- function(s, n, d, e) {
  n <- .bi_trim(n); d <- .bi_trim(d)
  if (s == 0L || (length(n) == 1L && n[1L] == 0)) return(.rat_zero())
  repeat {
    dv <- .bi_div_small(n, 10)
    if (dv$r != 0) break
    n <- dv$q
    e <- e + 1L
  }
  repeat {
    dv <- .bi_div_small(d, 10)
    if (dv$r != 0) break
    d <- dv$q
    e <- e - 1L
  }
  if (length(n) == 1L && length(d) == 1L) {
    x <- n[1L]; y <- d[1L]
    while (y != 0) {
      r <- x %% y
      x <- y
      y <- r
    }
    if (x > 1) {
      n <- n[1L] / x
      d <- d[1L] / x
    }
  } else {
    repeat {
      if ((n[1L] %% 2) == 0 && (d[1L] %% 2) == 0) {
        n <- .bi_div_small(n, 2)$q
        d <- .bi_div_small(d, 2)$q
      } else break
    }
    repeat {
      dn <- .bi_div_small(n, 5); dd <- .bi_div_small(d, 5)
      if (dn$r == 0 && dd$r == 0) {
        n <- dn$q; d <- dd$q
      } else break
    }
  }
  list(s = as.integer(sign(s)), n = n, d = d, e = as.integer(e))
}

.rat_int <- function(k) {
  if (k == 0) return(.rat_zero())
  .rat_norm(if (k > 0) 1L else -1L, abs(k), 1, 0L)
}

.rat_parse <- function(str) {
  s <- trimws(str)
  sgn <- 1L
  if (startsWith(s, "-")) {
    sgn <- -1L
    s <- substring(s, 2L)
  } else if (startsWith(s, "+")) {
    s <- substring(s, 2L)
  }
  parts <- strsplit(s, "[eE]", perl = TRUE)[[1L]]
  mant <- parts[1L]
  exp_p <- if (length(parts) == 2L) as.integer(parts[2L]) else 0L
  if (is.na(exp_p)) return(NULL)
  dot_p <- strsplit(mant, ".", fixed = TRUE)[[1L]]
  int_s <- dot_p[1L]
  frac_s <- if (length(dot_p) == 2L) dot_p[2L] else ""
  digs <- paste0(int_s, frac_s)
  e <- exp_p - nchar(frac_s)
  digs <- sub("^0+", "", digs)
  if (!nzchar(digs)) return(.rat_zero())
  n <- 0
  pos <- 1L
  len <- nchar(digs)
  while (pos <= len) {
    end <- min(len, pos + 5L)
    chunk <- substr(digs, pos, end)
    n <- .bi_add(.bi_mul_small(n, 10^(end - pos + 1L)), as.numeric(chunk))
    pos <- end + 1L
  }
  .rat_norm(sgn, n, 1, e)
}

.rat_neg <- function(a) {
  if (a$s == 0L) return(a)
  a$s <- -a$s
  a
}

.rat_add <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NULL)
  if (a$s == 0L) return(b)
  if (b$s == 0L) return(a)
  de <- a$e - b$e
  if (abs(de) > 200L) return(NULL)
  e_lo <- min(a$e, b$e)
  na <- if (de > 0L) .bi_mul_pow10(a$n, de) else a$n
  nb <- if (de < 0L) .bi_mul_pow10(b$n, -de) else b$n
  if (identical(a$d, b$d)) {
    t1 <- na; t2 <- nb; den <- a$d
  } else {
    t1 <- .bi_mul(na, b$d)
    t2 <- .bi_mul(nb, a$d)
    den <- .bi_mul(a$d, b$d)
  }
  if (a$s == b$s) {
    .rat_norm(a$s, .bi_add(t1, t2), den, e_lo)
  } else {
    cmp <- .bi_cmp(t1, t2)
    if (cmp == 0L) return(.rat_zero())
    if (cmp > 0L) .rat_norm(a$s, .bi_sub(t1, t2), den, e_lo)
    else .rat_norm(b$s, .bi_sub(t2, t1), den, e_lo)
  }
}

.rat_mul <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NULL)
  if (a$s == 0L || b$s == 0L) return(.rat_zero())
  .rat_norm(a$s * b$s, .bi_mul(a$n, b$n), .bi_mul(a$d, b$d), a$e + b$e)
}

.rat_div <- function(a, b) {
  if (is.null(a) || is.null(b) || b$s == 0L) return(NULL)
  if (a$s == 0L) return(.rat_zero())
  .rat_norm(a$s * b$s, .bi_mul(a$n, b$d), .bi_mul(a$d, b$n), a$e - b$e)
}

.rat_eq <- function(a, b) {
  if (is.null(a) || is.null(b) || a$s != b$s) return(FALSE)
  if (a$s == 0L) return(TRUE)
  de <- a$e - b$e
  if (abs(de) > 200L) return(FALSE)
  na <- if (de > 0L) .bi_mul_pow10(a$n, de) else a$n
  nb <- if (de < 0L) .bi_mul_pow10(b$n, -de) else b$n
  .bi_cmp(.bi_mul(na, b$d), .bi_mul(nb, a$d)) == 0L
}

.bi_to_double_scaled <- function(a) {
  a <- .bi_trim(a)
  k <- length(a)
  if (k == 1L) return(list(val = a[1L], exp2 = 0L))
  # Keep top 3 limbs (> 72 bits > 53-bit double precision) with power-of-2 shift.
  take <- seq.int(max(1L, k - 2L), k)
  v <- 0
  for (i in rev(take)) v <- v * 16777216 + a[i]
  list(val = v, exp2 = 24L * (take[1L] - 1L))
}

.rat_to_double <- function(a) {
  if (is.null(a) || a$s == 0L) return(0)
  ns <- .bi_to_double_scaled(a$n)
  ds <- .bi_to_double_scaled(a$d)
  de2 <- ns$exp2 - ds$exp2
  if (abs(de2) > 900L || abs(a$e) > 300L) {
    v <- exp(log(ns$val) - log(ds$val) + de2 * log(2) + a$e * log(10))
  } else {
    v <- (ns$val / ds$val) * 2^de2
    if (a$e > 0L) {
      v <- v * 10^a$e
    } else if (a$e < 0L) {
      v <- v / 10^(-a$e)
    }
  }
  a$s * v
}

.rat_proportional <- function(u, v) {
  if (is.null(u) || is.null(v) || !length(u) || !identical(names(u), names(v))) return(FALSE)
  if (length(u) == 1L) return(TRUE)
  u1 <- u[[1L]]; v1 <- v[[1L]]
  for (k in 2L:length(u)) {
    if (!.rat_eq(.rat_mul(u1, v[[k]]), .rat_mul(u[[k]], v1))) return(FALSE)
  }
  TRUE
}

.wrap_num_literals <- function(text) {
  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  out <- character(0)
  i <- 1L
  is_dig <- function(ch) ch >= "0" && ch <= "9"
  is_id_start <- function(ch) (ch >= "a" && ch <= "z") || (ch >= "A" && ch <= "Z") || ch == "_"
  is_id_cont <- function(ch) is_id_start(ch) || is_dig(ch) || ch == "."
  while (i <= n) {
    ch <- chars[i]
    if (ch %in% c("'", '"', "\u0060")) {
      q <- ch
      j <- i + 1L
      while (j <= n && chars[j] != q) j <- j + 1L
      if (j <= n) j <- j + 1L
      out <- c(out, paste0(chars[i:(j - 1L)], collapse = ""))
      i <- j
    } else if (ch == "[" || ch == "{") {
      close_ch <- if (ch == "[") "]" else "}"
      depth <- 1L
      j <- i + 1L
      while (j <= n && depth > 0L) {
        if (chars[j] == ch) depth <- depth + 1L
        else if (chars[j] == close_ch) depth <- depth - 1L
        j <- j + 1L
      }
      out <- c(out, paste0(chars[i:(j - 1L)], collapse = ""))
      i <- j
    } else if (is_id_start(ch) || (ch == "." && (i == n || !is_dig(chars[i + 1L])))) {
      j <- i + 1L
      while (j <= n && is_id_cont(chars[j])) j <- j + 1L
      out <- c(out, paste0(chars[i:(j - 1L)], collapse = ""))
      i <- j
    } else if (is_dig(ch) || (ch == "." && i < n && is_dig(chars[i + 1L]))) {
      j <- i
      while (j <= n && is_dig(chars[j])) j <- j + 1L
      if (j <= n && chars[j] == ".") {
        j <- j + 1L
        while (j <= n && is_dig(chars[j])) j <- j + 1L
      }
      if (j <= n && (chars[j] == "e" || chars[j] == "E")) {
        k <- j + 1L
        if (k <= n && (chars[k] == "+" || chars[k] == "-")) k <- k + 1L
        if (k <= n && is_dig(chars[k])) {
          j <- k
          while (j <= n && is_dig(chars[j])) j <- j + 1L
        }
      }
      lit <- paste0(chars[i:(j - 1L)], collapse = "")
      out <- c(out, paste0(".__num__(\"", lit, "\")"))
      i <- j
    } else {
      out <- c(out, ch)
      i <- i + 1L
    }
  }
  paste0(out, collapse = "")
}

.local_affine_labels <- function(text) {
  pattern <- paste0("(\u0060[^\u0060]*\u0060)|",
    "([[:alpha:]_.][[:alnum:]_.:]*(?:\\[[^][]+\\]|\\{[1-9][0-9]*\\}))")
  at <- gregexpr(pattern, text, perl = TRUE)
  tokens <- regmatches(text, at)[[1L]]
  if (!length(tokens)) return(text)
  wrap <- !startsWith(tokens, "\u0060")
  tokens[wrap] <- gsub("\\[(['\"])([^'\"]+)\\1\\]$", "[\\2]", tokens[wrap], perl = TRUE)
  if (any(wrap)) tokens[wrap] <- paste0("\u0060", tokens[wrap], "\u0060")
  regmatches(text, at) <- list(tokens)
  text
}

.parse_declared_exact <- function(text, leaf_map, calls) {
  tryCatch({
    text <- trimws(text)
    if (text %in% names(leaf_map)) {
      return(setNames(list(.rat_int(1L)), leaf_map[[text]]))
    }
    wrapped <- .wrap_num_literals(.local_affine_labels(text))
    expr <- parse(text = wrapped, keep.source = FALSE)
    if (length(expr) != 1L) return(NULL)
    unwrap_node <- function(nd) {
      if (is.call(nd) && is.symbol(nd[[1L]]) && identical(as.character(nd[[1L]]), ".__num__")) {
        return(as.numeric(nd[[2L]]))
      }
      if (is.call(nd)) {
        for (k in seq_along(nd)) nd[[k]] <- unwrap_node(nd[[k]])
      }
      nd
    }
    mk_scalar <- function(r) list(terms = list(), scalar = r)
    mk_leaf <- function(name) {
      id <- leaf_map[[name]]
      if (is.null(id)) stop("unmapped")
      list(terms = setNames(list(.rat_int(1L)), id), scalar = .rat_zero())
    }
    scale_e <- function(x, r) {
      if (is.null(r)) stop("bad")
      if (r$s == 0L) return(mk_scalar(.rat_zero()))
      ts <- lapply(x$terms, .rat_mul, b = r)
      if (any(vapply(ts, is.null, logical(1)))) stop("bad")
      sc <- .rat_mul(x$scalar, r)
      if (is.null(sc)) stop("bad")
      list(terms = ts, scalar = sc)
    }
    add_e <- function(a, b) {
      keys <- sort(union(names(a$terms), names(b$terms)))
      ts <- list()
      for (k in keys) {
        va <- a$terms[[k]]; vb <- b$terms[[k]]
        v <- if (is.null(va)) vb else if (is.null(vb)) va else .rat_add(va, vb)
        if (is.null(v)) stop("bad")
        if (v$s != 0L) ts[[k]] <- v
      }
      sc <- .rat_add(a$scalar, b$scalar)
      if (is.null(sc)) stop("bad")
      list(terms = ts, scalar = sc)
    }
    visit <- function(node) {
      if (is.call(node) && is.symbol(node[[1L]]) && identical(as.character(node[[1L]]), ".__num__")) {
        r <- .rat_parse(node[[2L]])
        if (is.null(r)) stop("bad")
        return(mk_scalar(r))
      }
      if (is.numeric(node) && length(node) == 1L && is.finite(node)) {
        r <- .rat_parse(sprintf("%.17g", node))
        if (is.null(r)) stop("bad")
        return(mk_scalar(r))
      }
      if (is.symbol(node)) return(mk_leaf(as.character(node)))
      if (!is.call(node) || !is.symbol(node[[1L]])) stop("bad")
      op <- as.character(node[[1L]])
      if (op %in% calls) {
        return(mk_leaf(gsub(", ", ",", deparse1(unwrap_node(node)), fixed = TRUE)))
      }
      if (op == "(" && length(node) == 2L) return(visit(node[[2L]]))
      if (op == ":" && length(node) == 3L) return(mk_leaf(deparse1(unwrap_node(node))))
      if (op == "[" && length(node) == 3L) {
        nd <- unwrap_node(node)
        return(mk_leaf(paste0(nd[[2L]], "[", nd[[3L]], "]")))
      }
      a <- visit(node[[2L]])
      if (length(node) == 2L) return(if (op == "-") scale_e(a, .rat_int(-1L)) else a)
      b <- visit(node[[3L]])
      if (op == "+") return(add_e(a, b))
      if (op == "-") return(add_e(a, scale_e(b, .rat_int(-1L))))
      if (!length(b$terms)) {
        if (op == "/") {
          inv <- .rat_div(.rat_int(1L), b$scalar)
          if (is.null(inv)) stop("bad")
          return(scale_e(a, inv))
        }
        return(scale_e(a, b$scalar))
      }
      if (!length(a$terms) && op == "*") return(scale_e(b, a$scalar))
      stop("bad")
    }
    res <- visit(expr[[1L]])
    if (!length(res$terms)) return(list())
    res$terms[order(names(res$terms))]
  }, error = function(e) NULL)
}

.level_selector <- function(name, level, labels) {
  parts <- trimws(strsplit(level, ",", fixed = TRUE)[[1L]])
  if (length(parts) > 1L && all(grepl("=", parts, fixed = TRUE))) {
    keys <- trimws(sub("=.*$", "", parts))
    axes <- strsplit(name, ":", fixed = TRUE)[[1L]]
    if (anyDuplicated(keys) || !all(keys %in% axes)) .invalid("Use one selector for each requested factor.")
    values <- trimws(sub("^[^=]*=", "", parts))
    level <- paste(values[match(intersect(axes, keys), keys)], collapse = ",")
  }
  selected <- paste0(name, "[", level, "]")
  if (sum(labels == selected) != 1L) .invalid(paste("Unknown or ambiguous level", selected))
  selected
}

.operand <- function(object, label, standardized, component) {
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
    label <- paste0("log_tau_", sub("^\\(log_tau\\) ", "", label))
    component <- "scale"
  }
  if (!inherits(object, "marginal_means.brma")) {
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
    } else bt_basis(design)
    target$weights <- .contrast_row(basis, index)[colnames(target$weights)]
    target$offset <- 0
    return(target)
  }
  level <- grepl("^[^][]+\\[[^][]+\\]$", label)
  name <- if (level) sub("\\[.*$", "", label) else label
  target <- .target(object, name, standardized, component = component, keep_reference = level)
  map <- target$weights
  if (level) {
    level_name <- sub("^[^[]+\\[([^]]+)\\]$", "\\1", label)
    matcher <- .level_selector(target$term, sub("^dif: ", "", level_name), rownames(map))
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
  if (!is.null(x$weight_exp)) {
    x$weight_exp <- lapply(x$weight_exp, .exp_scale, mult = multiple)
    x$weights <- .exp_lead(x$weight_exp)
    x$weights_err <- .exp_err(x$weight_exp)
  } else {
    x$weights <- x$weights * multiple
  }
  if (!is.null(x$parts_exp)) {
    x$parts_exp <- lapply(x$parts_exp, function(pe) lapply(pe, .exp_scale, mult = multiple))
    x$parts <- lapply(x$parts_exp, .exp_lead)
  } else {
    x$parts <- lapply(x$parts, function(w) w * multiple)
  }
  if (!is.null(x$declared_exp)) {
    if (multiple == 0) {
      x$declared_exp <- list()
    } else {
      x$declared_exp <- lapply(x$declared_exp, .exp_scale, mult = multiple)
    }
  }
  if (!is.null(x$declared_base)) {
    if (multiple == 0) {
      x$declared_base <- numeric(0)
      x$declared_scale <- 1
    } else {
      x$declared_scale <- x$declared_scale * multiple
    }
  }
  if (!is.null(x$declared_exact)) {
    if (multiple == 0) {
      x$declared_exact <- list()
    } else if (multiple == -1) {
      x$declared_exact <- lapply(x$declared_exact, .rat_neg)
    } else if (multiple != 1) {
      rm <- .rat_parse(sprintf("%.17g", multiple))
      x$declared_exact <- if (is.null(rm)) NULL else lapply(x$declared_exact, .rat_mul, b = rm)
    }
  }
  off <- .offset_parts(x)
  x$offset <- x$offset * multiple
  if (multiple == 0 || !length(off$w)) {
    x$offset_w <- numeric(0)
    x$offset_x <- numeric(0)
  } else {
    split_c <- 134217729
    cm <- split_c * multiple
    mh <- cm - (cm - multiple)
    ml <- multiple - mh
    nw <- numeric(0)
    nx <- numeric(0)
    for (k in seq_along(off$w)) {
      wk <- off$w[k]
      xk <- off$x[k]
      p <- wk * multiple
      cw <- split_c * wk
      wh <- cw - (cw - wk)
      wl <- wk - wh
      ep <- ((wh * mh - p) + wh * ml + wl * mh) + wl * ml
      if (!is.finite(ep)) ep <- 0
      if (ep != 0) {
        nw <- c(nw, p, ep)
        nx <- c(nx, xk, xk)
      } else {
        nw <- c(nw, p)
        nx <- c(nx, xk)
      }
    }
    x$offset_w <- nw
    x$offset_x <- nx
  }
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

.add_weight_exp <- function(ea, eb) {
  nms <- names(ea)
  out <- vector("list", length(nms))
  names(out) <- nms
  for (i in seq_along(nms)) {
    out[[i]] <- .exp_add_cancel(ea[[i]], eb[[i]])
  }
  out
}

.affine_sum <- function(a, b) {
  oa <- .offset_parts(a)
  ob <- .offset_parts(b)
  if (!length(a$weights)) {
    b$offset <- b$offset + a$offset
    b$offset_w <- c(ob$w, oa$w)
    b$offset_x <- c(ob$x, oa$x)
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- a$offset + b$offset
    a$offset_w <- c(oa$w, ob$w)
    a$offset_x <- c(oa$x, ob$x)
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("These targets use different coordinate systems.")
  a$offset <- a$offset + b$offset
  a$offset_w <- c(oa$w, ob$w)
  a$offset_x <- c(oa$x, ob$x)
  if (!is.null(a$declared_exp) && !is.null(b$declared_exp)) {
    keys <- sort(union(names(a$declared_exp), names(b$declared_exp)))
    de <- list()
    for (k in keys) {
      va <- a$declared_exp[[k]]; vb <- b$declared_exp[[k]]
      v <- if (is.null(va)) vb else if (is.null(vb)) va else .exp_add_cancel(va, vb)
      if (!(length(v) == 1L && v[1L] == 0)) de[[k]] <- v
    }
    a$declared_exp <- de
  } else {
    a$declared_exp <- NULL
  }
  if (!is.null(a$declared_exact) && !is.null(b$declared_exact)) {
    keys <- sort(union(names(a$declared_exact), names(b$declared_exact)))
    ts <- list()
    ok_ex <- TRUE
    for (k in keys) {
      va <- a$declared_exact[[k]]; vb <- b$declared_exact[[k]]
      v <- if (is.null(va)) vb else if (is.null(vb)) va else .rat_add(va, vb)
      if (is.null(v)) {
        ok_ex <- FALSE
        break
      }
      if (v$s != 0L) ts[[k]] <- v
    }
    a$declared_exact <- if (ok_ex) ts else NULL
  } else {
    a$declared_exact <- NULL
  }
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
    if (!is.null(a$weight_exp) && !is.null(b$weight_exp)) {
      a$weight_exp <- .add_weight_exp(a$weight_exp, b$weight_exp)
      a$weights <- .exp_lead(a$weight_exp)
      a$weights_err <- .exp_err(a$weight_exp)
    } else {
      a$weights <- .add_coordinates(a$weights, b$weights)
      a$weight_exp <- NULL
      a$weights_err <- NULL
    }
    a$parts_exp <- NULL
    return(a)
  }
  if (!is.null(a$parts_exp) && !is.null(b$parts_exp)) {
    for (key in names(b$parts_exp)) {
      old <- a$parts_exp[[key]]
      a$parts_exp[[key]] <- if (is.null(old)) b$parts_exp[[key]] else .add_weight_exp(old, b$parts_exp[[key]])
      a$parts[[key]] <- .exp_lead(a$parts_exp[[key]])
    }
    a$weight_exp <- Reduce(.add_weight_exp, a$parts_exp)
    a$weights <- .exp_lead(a$weight_exp)
    a$weights_err <- .exp_err(a$weight_exp)
  } else {
    for (key in names(b$parts)) {
      old <- a$parts[[key]]
      a$parts[[key]] <- if (is.null(old)) b$parts[[key]] else .add_coordinates(old, b$parts[[key]])
    }
    a$weights <- Reduce(.add_coordinates, a$parts)
    a$weight_exp <- NULL
    a$weights_err <- NULL
    a$parts_exp <- NULL
  }
  used <- names(a$parts)[vapply(a$parts, function(w) any(w != 0), logical(1))]
  a$gate <- if (length(used) == 1L) used else NULL
  a
}

# Parse the expression but never evaluate it in R. Only affine arithmetic
# and literal scalar references can become target coordinates.
.affine <- function(text, object, standardized, component) {
  leaf_map <- list()
  label <- function(name) {
    item <- .operand(object, name, standardized, component)
    item$weight_exp <- setNames(lapply(unname(item$weights), function(v) v), names(item$weights))
    item$weights_err <- setNames(numeric(length(item$weights)), names(item$weights))
    if (!is.null(item$gate)) {
      item$parts <- setNames(list(item$weights), item$gate)
      item$parts_exp <- setNames(list(item$weight_exp), item$gate)
    }
    leaf_id <- paste(
      if (is.null(item$component)) "" else item$component,
      paste(names(item$weights), sprintf("%.17g", unname(item$weights)), sep = "=", collapse = ","),
      if (!is.null(item$cases)) paste0("scalar:", item$term) else "",
      sep = "|"
    )
    leaf_map[[name]] <<- leaf_id
    item$declared_base <- setNames(1, leaf_id)
    item$declared_scale <- 1
    item$declared_exp <- setNames(list(1), leaf_id)
    item$declared_exact <- setNames(list(.rat_int(1L)), leaf_id)
    item$offset_w <- numeric(0)
    item$offset_x <- numeric(0)
    item
  }
  text <- trimws(text)
  context <- .inference_context(object)
  if (!is.null(context$component_scale) && !is.null(.scale_reference(context, text))) return(label(text))
  if (grepl("^\\((mu|log_tau)\\) ", text)) return(label(text))
  if (.component_coordinate(context$mv, text) %in% .scalar_catalog(context) || !is.null(.random_id(context, text))) return(label(text))
  calls <- c("tau", "tau2", "tau2_prop", "tau_mult", "tau2_mult", "rho", "rho_total")
  res <- tryCatch(BayesTools::bt_affine(text, label, .affine_scale, .affine_sum, calls = calls),
    BayesTools_hypothesis_statement = function(e) {
      # Only convert syntax failures from the shared parser. A condition
      # raised by the domain resolver already identifies the target error.
      if (inherits(e, "bt_error")) .invalid(conditionMessage(e))
      stop(e)
    })
  if (length(res$weights)) {
    exact_decl <- .parse_declared_exact(text, leaf_map, calls)
    if (!is.null(exact_decl)) res$declared_exact <- exact_decl
  }
  res
}

.project_target <- function(a, target, conditional, offset = 0) {
  if (!is.null(target$cases)) {
    result <- .scalar_projection(a, target, conditional)
    off <- .offset_parts_norm(offset)
    if (length(off$w)) {
      result$values <- matrix(.add_const_offset(as.numeric(result$values), off), ncol = 1L)
    }
    return(result)
  }
  w <- target$weights
  result <- bt_project(a$fit, matrix(w, nrow = 1L, dimnames = list(NULL, names(w))),
                       conditional = conditional, event = target$gate, offset = offset)
  if (!is.null(target$defined) && !all(target$defined)) {
    keep <- target$defined[result$event]
    if (!any(keep)) .density_stop("No defined conditional correlation rows.", kind = "method")
    result$event <- result$event & target$defined
    result$atom <- result$atom[keep, , drop = FALSE]
    result$values <- result$values[keep, , drop = FALSE]
  }
  result
}

.prior_at <- function(a, target, threshold, conditional, need = "all", offset = 0) {
  if (!is.null(target$cases)) return(.scalar_prior(target, threshold, conditional, need = need, offset = offset))
  BayesTools::bt_linear_probability(a$fit$model, target$weights, threshold, conditional, target$gate,
                                    offset = offset, weight_err = .target_weight_err_arg(target))
}

# Partition probabilities for a single atomic prior component (point mass or
# pure continuous law) at sorted canonical boundaries b_1 < ... < b_m.
# Validates finiteness, complementarity, monotonicity, and total mass just as
# BayesTools::bt_linear_partition() does.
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

# Partition probabilities on target's OWN raw scale at strictly increasing
# thresholds t_1 < ... < t_m (no /pivot * pivot round-trip), or at explicit
# per-leaf boundary specifications without rescaling or offset collapsing.
# Deterministic scalar branches are evaluated forward in output coordinates.
.prior_partition_masses <- function(a, target, thresholds, conditional, separate_atoms = FALSE,
                                    eval_weights = NULL, offset = 0, boundary_specs = NULL,
                                    eval_offsets = NULL) {
  use_specs <- !is.null(boundary_specs)
  m_b <- if (use_specs) length(boundary_specs) else length(thresholds)
  if (m_b == 0L && !separate_atoms) return(1)
  if (!is.null(target$cases)) {
    branches <- .scalar_prior_cases(target, conditional, expand_scale_shift = TRUE)
    probs <- vapply(branches, function(x) x$probability, 0)
    wt_vec <- probs / sum(probs)
    off <- .offset_parts_norm(offset)
    w_exp <- .target_weight_exp(target, 1L)
    w <- w_exp[length(w_exp)]
    pos_w <- w > 0
    if (!use_specs) {
      y_vec <- vapply(thresholds, function(ti) {
        yi <- -.exact_sum_prods(c(off$w, -1), c(off$x, ti)) / w
        if (length(w_exp) > 1L && is.finite(yi) && yi != 0) {
          yi <- yi - .exact_sum_prods(c(w_exp, off$w, -1), c(rep(yi, length(w_exp)), off$x, ti)) / w
        }
        yi
      }, numeric(1))
      if (isTRUE(target$logged)) y_vec <- exp(y_vec)
      x_vec <- if (target$power == 2L) ifelse(y_vec >= 0, sqrt(pmax(0, y_vec)), y_vec) else y_vec
    }
    mass <- numeric(2L * m_b + 1L)
    atoms <- list()
    for (k in seq_along(branches)) {
      s <- branches[[k]]
      raw_val <- .scalar_raw_point_value(s)
      if (!is.null(raw_val)) {
        if (separate_atoms) {
          atoms[[length(atoms) + 1L]] <- list(probability = wt_vec[k], raw_value = raw_val)
        } else if (use_specs) {
          bel_v <- abv_v <- atm_v <- numeric(m_b)
          for (i in seq_len(m_b)) {
            sp <- boundary_specs[[i]]
            out_val <- .add_const_offset(.scalar_forward_value(raw_val, sp$target), sp$offset)
            b_i <- as.numeric(out_val < sp$at)
            a_i <- as.numeric(out_val > sp$at)
            atm_v[i] <- as.numeric(out_val == sp$at)
            bel_v[i] <- if (isTRUE(sp$flip)) a_i else b_i
            abv_v[i] <- if (isTRUE(sp$flip)) b_i else a_i
          }
          mass <- mass + wt_vec[k] * .cells_from_component(bel_v, abv_v, atm_v)
        } else {
          out_val <- .add_const_offset(.scalar_forward_value(raw_val, target), off)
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
      if (use_specs) {
        bel_v <- abv_v <- atm_v <- numeric(m_b)
        for (i in seq_len(m_b)) {
          sp <- boundary_specs[[i]]
          t_sp <- sp$target
          w_sp <- unname(t_sp$weights[1L])
          off_sp <- .offset_parts_norm(sp$offset)
          p_exact <- .scalar_plain_branch_prob(s, t_sp, sp$at, off_sp, need = "probability")
          if (!is.null(p_exact)) {
            b_i <- p_exact[["below"]]; a_i <- p_exact[["above"]]; atm_i <- p_exact[["atom"]]
          } else {
            w_sp_exp <- .target_weight_exp(t_sp, 1L)
            y_i <- -.exact_sum_prods(c(off_sp$w, -1), c(off_sp$x, sp$at)) / w_sp
            if (length(w_sp_exp) > 1L && is.finite(y_i) && y_i != 0) {
              y_i <- y_i - .exact_sum_prods(c(w_sp_exp, off_sp$w, -1),
                                            c(rep(y_i, length(w_sp_exp)), off_sp$x, sp$at)) / w_sp
            }
            if (isTRUE(t_sp$logged)) y_i <- exp(y_i)
            x_i <- if (t_sp$power == 2L && y_i >= 0) sqrt(y_i) else y_i
            p <- .scalar_probability(s, x_i, need = "probability")
            b_i <- if (w_sp > 0) p$below else p$above
            a_i <- if (w_sp > 0) p$above else p$below
            atm_i <- p$atom
          }
          bel_v[i] <- if (isTRUE(sp$flip)) a_i else b_i
          abv_v[i] <- if (isTRUE(sp$flip)) b_i else a_i
          atm_v[i] <- atm_i
        }
        mass <- mass + wt_vec[k] * .cells_from_component(bel_v, abv_v, atm_v)
      } else {
        bel_v <- abv_v <- atm_v <- numeric(m_b)
        for (i in seq_len(m_b)) {
          p_exact <- .scalar_plain_branch_prob(s, target, thresholds[i], off, need = "probability")
          if (!is.null(p_exact)) {
            bel_v[i] <- p_exact[["below"]]
            abv_v[i] <- p_exact[["above"]]
            atm_v[i] <- p_exact[["atom"]]
          } else {
            p <- .scalar_probability(s, x_vec[i], need = "probability")
            bel_v[i] <- if (pos_w) p$below else p$above
            abv_v[i] <- if (pos_w) p$above else p$below
            atm_v[i] <- p$atom
          }
        }
        mass <- mass + wt_vec[k] * .cells_from_component(bel_v, abv_v, atm_v)
      }
    }
    if (separate_atoms) return(list(continuous = mass, atoms = atoms))
    return(mass)
  }
  bt_specs <- if (use_specs) {
    lapply(boundary_specs, function(sp) {
      out <- list(weights = sp$weights, at = sp$at, offset = sp$offset, flip = sp$flip)
      sp_we <- if (!is.null(sp$target)) .target_weight_err_arg(sp$target) else sp$weight_err
      if (!is.null(sp_we) && (is.list(sp_we) || any(sp_we != 0))) out$weight_err <- sp_we
      out
    })
  }
  BayesTools::bt_linear_partition(a$fit$model, target$weights, thresholds, conditional, target$gate,
                                  separate_atoms = separate_atoms, eval_weights = eval_weights,
                                  offset = offset, boundary_specs = bt_specs,
                                  eval_offsets = eval_offsets, weight_err = .target_weight_err_arg(target))
}

.point_evidence <- function(a, target, threshold, conditional, method, control, label, offset = 0) {
  prior <- .prior_at(a, target, threshold, conditional, need = "density", offset = offset)
  if (prior$atom > 0) {
    stop(errorCondition("A point mass at this null precludes a Savage-Dickey comparison. Resolve inclusion first.",
      class = c("BayesTools_point_mass_at_null", "BayesTools_linear_target_unavailable", "BayesTools_hypothesis_ordinate",
                "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (is.infinite(prior$density)) {
    stop(errorCondition("A point test needs a finite prior ordinate. Test a positive SD or an interval.",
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
  off_p <- .offset_parts_norm(offset)
  threshold <- -.exact_sum_prods(c(off_p$w, -1), c(off_p$x, threshold))
  jacobian <- 1
  variance_zero <- FALSE
  if (is.null(target$cases)) {
    x <- as.numeric(z$values)[active]
  } else {
    x <- z$raw[active]
    w_exp <- .target_weight_exp(target, 1L)
    multiplier <- w_exp[length(w_exp)]
    threshold <- threshold / multiplier
    if (length(w_exp) > 1L && is.finite(threshold) && threshold != 0) {
      threshold <- threshold - .exact_sum_prods(c(w_exp, off_p$w, -1),
                                                c(rep(threshold, length(w_exp)), off_p$x, requested)) / multiplier
    }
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
  if (method %in% c("qCMDE", "IWMDE")) {
    estimate <- .ordinate_result(a, target, z, threshold, method, control, label,
                                 variance_scale = variance_zero)
    density <- estimate$density
    diagnostics <- estimate$diagnostics
  } else {
    if (length(x) < 2L || !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      .density_stop("Continuous density estimation requires varying draws.")
    }
    if (method == "normal") {
      density <- mean(active) * stats::dnorm(threshold, mean(x), stats::sd(x))
    } else {
      bounds <- if (!is.null(target$cases)) .scalar_bounds(z) else {
        BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate)
      }
      if (variance_zero) bounds <- pmax(0, bounds)^2
      bw <- stats::bw.nrd0(x)
      density <- BayesTools::bt_reflect_kde(x, threshold, bounds = bounds, bw = bw) *
        (length(x) / length(z$values))
    }
    if (!is.finite(density) || density <= 0) .density_stop("The posterior density is unavailable at the point.")
  }
  if (jacobian <= 0) .density_stop("The point transformation is singular.", kind = "method")
  density <- density / jacobian
  if (!is.null(diagnostics)) {
    diagnostics$requested_value <- requested
    diagnostics$ordinate <- density
    diagnostics$log_ordinate <- log(density)
  }
  list(log_bf = log(prior$density) - log(density), prior_density = prior$density,
       posterior_density = density, diagnostics = diagnostics, event = z$event,
       contributors = z$contributors[[1L]])
}

.atom_satisfies_bound <- function(atom, target, bnd, slot, is_linear, side) {
  if (is.null(bnd)) return(TRUE)
  if (.has_weight_err(target)) {
    off <- .offset_parts_norm(bnd$offset)
    if (is_linear) {
      w_nz <- target$weights != 0 | target$weights_err != 0
      nms <- names(target$weights)[w_nz]
      if (length(nms) && all(nms %in% names(atom$locations))) {
        w_exps <- .target_weight_exp(target)[nms]
        ws_a <- unlist(w_exps, use.names = FALSE)
        xs_a <- rep(unname(atom$locations[nms]), lengths(w_exps))
        d <- .exact_sum_prods(c(ws_a, off$w, -1), c(xs_a, off$x, bnd$at))
        return(if (side == "lower") (d > 0 || (bnd$inc && d == 0)) else (d < 0 || (bnd$inc && d == 0)))
      }
    } else if (!isTRUE(target$logged) && target$power == 1L) {
      w_exp <- .target_weight_exp(target, 1L)
      d <- .exact_sum_prods(c(w_exp, off$w, -1), c(rep(atom$raw_value, length(w_exp)), off$x, bnd$at))
      return(if (side == "lower") (d > 0 || (bnd$inc && d == 0)) else (d < 0 || (bnd$inc && d == 0)))
    }
  }
  v <- if (is_linear) atom$values[slot] else {
    .add_const_offset(.scalar_forward_value(atom$raw_value, target), bnd$offset)
  }
  if (side == "lower") (v > bnd$at || (bnd$inc && v == bnd$at)) else (v < bnd$at || (bnd$inc && v == bnd$at))
}

# Partition a scalar axis at the distinct thresholds. The open intervals
# and individual endpoints are separate cells, so complements and unions
# preserve spikes instead of assigning all boundary mass to one side.
.region_expression <- function(object, lhs, standardized, conditional, method, control, component, parameter) {
  parts <- list()
  visit <- function(text) {
    text <- trimws(text)
    for (symbol in c("\\|", "&")) {
      pieces <- BayesTools::bt_tokens(text, symbol, outside = TRUE)
      if (length(pieces$op)) {
        if (any(!nzchar(pieces$terms))) .hypothesis_invalid("Use one & or | between two regions.")
        return(list(op = pieces$op[1L], children = lapply(pieces$terms, visit)))
      }
    }
    if (startsWith(text, "!")) return(list(op = "!", children = list(visit(substring(text, 2L)))))
    if (startsWith(text, "(") && endsWith(text, ")") &&
        !length(BayesTools::bt_tokens(text, "[<>=]", outside = TRUE)$op)) {
      return(visit(substr(text, 2L, nchar(text) - 1L)))
    }
    if (grepl("[&|]", text)) .hypothesis_invalid("Use parentheses around complete region expressions.")
    leaf <- .test_piece(object, text, standardized, conditional, method, control, component, parameter, leaf = TRUE)
    if (leaf$kind != "region") .hypothesis_invalid("Combine inequalities and intervals in logical regions.")
    parts[[length(parts) + 1L]] <<- leaf
    list(index = length(parts))
  }
  tree <- visit(lhs)
  first <- parts[[1L]]
  for (part in parts) {
    if (!.same_target_direction(part, first)$ok || !setequal(part$groups, first$groups) ||
        !identical(part$event, first$event)) {
      .hypothesis_invalid("Logical regions need one scalar target and inclusion event.")
    }
  }
  is_linear <- is.null(first$target$cases)
  use_decl <- if (is_linear) FALSE else {
    all(vapply(parts, function(p) .same_target_direction(p, first)$declared, logical(1)))
  }
  piv_exp_of <- .common_pivot_exp_fn(parts, use_decl)
  piv_exps <- lapply(parts, piv_exp_of)
  piv_leads <- vapply(piv_exps, function(e) e[length(e)], numeric(1))
  ref_idx <- which.max(abs(piv_leads))
  ref <- parts[[ref_idx]]
  ref_piv <- piv_leads[ref_idx]
  # Keep every leaf boundary in its own unrescaled coordinates and uncollapsed
  # offset, ordered on the positively oriented canonical axis u without ever
  # multiplying a boundary by ref_piv / part_piv.
  unique_specs <- list()
  insert_spec <- function(sp) {
    n_u <- length(unique_specs)
    if (n_u == 0L) {
      unique_specs[[1L]] <<- sp
      return(invisible(NULL))
    }
    pos <- n_u + 1L
    for (k in seq_len(n_u)) {
      cmp <- .exact_boundary_cmp(sp, unique_specs[[k]])
      if (cmp == 0) return(invisible(NULL))
      if (cmp < 0) {
        pos <- k
        break
      }
    }
    if (pos == n_u + 1L) {
      unique_specs[[n_u + 1L]] <<- sp
    } else {
      unique_specs <<- c(unique_specs[seq_len(pos - 1L)], list(sp), unique_specs[pos:n_u])
    }
    invisible(NULL)
  }
  leaf_lo_rec <- vector("list", length(parts))
  leaf_hi_rec <- vector("list", length(parts))
  leaf_u_inc <- vector("list", length(parts))
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    piv_exp_i <- piv_exps[[i]]
    piv_i <- piv_leads[i]
    if (piv_i > 0) {
      lo_b <- part$lo_bound
      hi_b <- part$hi_bound
      flip_i <- FALSE
    } else {
      lo_b <- part$hi_bound
      hi_b <- part$lo_bound
      flip_i <- TRUE
    }
    leaf_u_inc[[i]] <- c(if (!is.null(lo_b)) lo_b$inc else FALSE,
                         if (!is.null(hi_b)) hi_b$inc else FALSE)
    if (!is.null(lo_b)) {
      sp <- list(weights = part$target$weights, weight_err = part$target$weights_err,
                 target = part$target, at = lo_b$at,
                 offset = lo_b$offset, piv = piv_i, piv_exp = piv_exp_i, flip = flip_i)
      leaf_lo_rec[[i]] <- sp
      insert_spec(sp)
    }
    if (!is.null(hi_b)) {
      sp <- list(weights = part$target$weights, weight_err = part$target$weights_err,
                 target = part$target, at = hi_b$at,
                 offset = hi_b$offset, piv = piv_i, piv_exp = piv_exp_i, flip = flip_i)
      leaf_hi_rec[[i]] <- sp
      insert_spec(sp)
    }
  }
  find_spec_idx <- function(sp) {
    if (is.null(sp)) return(0L)
    for (k in seq_along(unique_specs)) {
      if (.exact_boundary_cmp(sp, unique_specs[[k]]) == 0) return(k)
    }
    0L
  }
  leaf_lo_idx <- vapply(leaf_lo_rec, find_spec_idx, integer(1))
  leaf_hi_idx <- vapply(leaf_hi_rec, find_spec_idx, integer(1))
  m_u <- length(unique_specs)
  a <- .inference_context(object)
  is_linear <- is.null(ref$target$cases)
  pos_ref_target <- if (ref_piv < 0) .negate_target(ref$target) else ref$target
  eval_w <- list()
  eval_off <- list()
  atom_lo_slot <- integer(length(parts))
  atom_hi_slot <- integer(length(parts))
  if (is_linear) {
    for (i in seq_along(parts)) {
      part <- parts[[i]]
      if (!is.null(part$lo_bound)) {
        eval_w[[length(eval_w) + 1L]] <- part$target$weights
        eval_off[[length(eval_off) + 1L]] <- part$lo_bound$offset
        atom_lo_slot[i] <- length(eval_w)
      }
      if (!is.null(part$hi_bound)) {
        if (!is.null(part$lo_bound) && identical(part$lo_bound$offset, part$hi_bound$offset)) {
          atom_hi_slot[i] <- atom_lo_slot[i]
        } else {
          eval_w[[length(eval_w) + 1L]] <- part$target$weights
          eval_off[[length(eval_off) + 1L]] <- part$hi_bound$offset
          atom_hi_slot[i] <- length(eval_w)
        }
      }
    }
  }
  part_res <- .prior_partition_masses(
    a, pos_ref_target, numeric(0), conditional,
    separate_atoms = TRUE,
    eval_weights = if (is_linear && length(eval_w)) eval_w else NULL,
    eval_offsets = if (is_linear && length(eval_off)) eval_off else NULL,
    boundary_specs = unique_specs
  )
  mass_cont <- part_res$continuous
  cells <- seq_along(mass_cont)
  evaluate <- function(node, sample) {
    if (!is.null(node$index)) {
      idx <- node$index
      part <- parts[[idx]]
      if (sample) return(part$indicator)
      ii <- leaf_u_inc[[idx]]
      lower <- if (leaf_lo_idx[idx] == 0L) 0L else 2L * leaf_lo_idx[idx]
      upper <- if (leaf_hi_idx[idx] == 0L) 2L * (m_u + 1L) else 2L * leaf_hi_idx[idx]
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
        ok_lo <- .atom_satisfies_bound(atom, part$target, part$lo_bound, atom_lo_slot[i], is_linear, "lower")
        ok_hi <- .atom_satisfies_bound(atom, part$target, part$hi_bound, atom_hi_slot[i], is_linear, "upper")
        ok_lo && ok_hi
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
  if (!leaf && (length(BayesTools::bt_tokens(lhs, "[&|]")$op) || startsWith(lhs, "!") ||
      (startsWith(lhs, "(") && endsWith(lhs, ")") && !length(BayesTools::bt_tokens(lhs, "[<>=]", TRUE)$op)))) {
    return(.region_expression(object, lhs, standardized, conditional, method, control, component, parameter))
  }
  a <- .inference_context(object)
  if (identical(lhs, "unconstrained")) return(list(label = lhs, score = 0, kind = "full", p = 1, q = 1))
  inequality <- "(<=|>=|==|!=|=|<|>)"
  parsed <- BayesTools::bt_tokens(lhs, inequality)
  op <- parsed$op
  terms <- parsed$terms
  if (!length(op) || length(op) > 2L || length(terms) != length(op) + 1L || any(!nzchar(terms))) {
    .invalid("Use a point, direction or interval comparison.")
  }
  parse_side <- function(x) {
    .affine(x, object, standardized, component)
  }
  exact_double <- function(off) {
    if (!length(off$w)) return(list(ok = TRUE, val = 0))
    if (length(off$w) == 1L && abs(off$w[1L]) == 1) {
      return(list(ok = TRUE, val = unname(off$w[1L] * off$x[1L])))
    }
    if (any(!is.finite(134217729 * off$w)) || any(!is.finite(134217729 * off$x)) ||
        any(!is.finite(off$w * off$x)) ||
        any(off$w != 0 & off$x != 0 & abs(off$w * off$x) < 1e-290)) {
      return(list(ok = FALSE, val = NA_real_))
    }
    e <- .exact_sum_prods_exp(off$w, off$x)
    list(ok = (length(e) == 1L && is.finite(e[1L])), val = e[length(e)])
  }
  lo_bound <- NULL
  hi_bound <- NULL
  if (length(op) == 2L) {
    target <- parse_side(terms[2L])
    lower <- parse_side(terms[1L])
    upper <- parse_side(terms[3L])
    lo_off <- .offset_parts(lower)
    hi_off <- .offset_parts(upper)
    tgt_off <- .offset_parts(target)
    if (length(lower$weights) || length(upper$weights) || !all(op %in% c("<", "<=")) ||
        .exact_sum_prods(c(hi_off$w, -lo_off$w), c(hi_off$x, lo_off$x)) <= 0) {
      .invalid("Specify an increasing interval with numeric endpoints.")
    }
    label <- terms[2L]
    lo_ex <- exact_double(lo_off)
    hi_ex <- exact_double(hi_off)
    orig_bounds <- c(if (lo_ex$ok) lo_ex$val else lower$offset,
                     if (hi_ex$ok) hi_ex$val else upper$offset)
    const_offset <- tgt_off
    bounds <- orig_bounds - target$offset
    lo_bound <- if (lo_ex$ok) {
      list(at = lo_ex$val, offset = tgt_off, inc = op[1L] == "<=")
    } else {
      list(at = 0, offset = .offset_parts_norm(list(w = c(tgt_off$w, -lo_off$w), x = c(tgt_off$x, lo_off$x))),
           inc = op[1L] == "<=")
    }
    hi_bound <- if (hi_ex$ok) {
      list(at = hi_ex$val, offset = tgt_off, inc = op[2L] == "<=")
    } else {
      list(at = 0, offset = .offset_parts_norm(list(w = c(tgt_off$w, -hi_off$w), x = c(tgt_off$x, hi_off$x))),
           inc = op[2L] == "<=")
    }
  } else {
    left <- parse_side(terms[1L])
    right <- parse_side(terms[2L])
    label <- terms[1L]
    if (!length(left$weights) && length(right$weights)) label <- terms[2L]
    lo_off <- .offset_parts(left)
    ro_off <- .offset_parts(right)
    ro_ex <- if (!length(right$weights)) exact_double(ro_off) else list(ok = FALSE, val = NA_real_)
    lo_ex <- if (!length(left$weights)) exact_double(lo_off) else list(ok = FALSE, val = NA_real_)
    if (!length(right$weights) && ro_ex$ok) {
      target <- left
      orig_bounds <- ro_ex$val
      const_offset <- lo_off
      bounds <- orig_bounds - target$offset
    } else if (!length(left$weights) && length(right$weights) && lo_ex$ok) {
      target <- .affine_scale(right, -1)
      orig_bounds <- -lo_ex$val
      const_offset <- .offset_parts(target)
      bounds <- orig_bounds - target$offset
    } else {
      target <- .affine_sum(left, .affine_scale(right, -1))
      orig_bounds <- 0
      const_offset <- .offset_parts(target)
      bounds <- -target$offset
    }
  }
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
  if (leaf && point) .hypothesis_invalid("Use inequalities or intervals in a logical region.")
  kind <- if (point) "point" else "region"
  if (point) {
    range <- rep(bounds, 2L)
    orig_range <- rep(orig_bounds, 2L)
    inclusive <- c(TRUE, TRUE)
    lo_bound <- list(at = orig_bounds, offset = const_offset, inc = TRUE)
    hi_bound <- list(at = orig_bounds, offset = const_offset, inc = TRUE)
  } else if (length(op) == 2L) {
    range <- bounds
    orig_range <- orig_bounds
    inclusive <- op == "<="
  } else {
    lower <- startsWith(op, ">")
    range <- if (lower) c(bounds, Inf) else c(-Inf, bounds)
    orig_range <- if (lower) c(orig_bounds, Inf) else c(-Inf, orig_bounds)
    inclusive <- rep(endsWith(op, "="), 2L)
    if (lower) {
      lo_bound <- list(at = orig_bounds, offset = const_offset, inc = endsWith(op, "="))
    } else {
      hi_bound <- list(at = orig_bounds, offset = const_offset, inc = endsWith(op, "="))
    }
  }
  # Preserve exact uncollapsed bounds/offsets and inclusivity for prior
  # evaluation and atom-exact partitions while keeping the canonical axis.
  raw_range <- range
  raw_inclusive <- inclusive
  orig_inclusive <- inclusive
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
  decl_exact <- target$declared_exact
  if (!is.null(decl_exact) && length(decl_exact)) {
    decl_exact <- decl_exact[order(names(decl_exact))]
    decl_vals <- vapply(decl_exact, .rat_to_double, numeric(1))
    pk <- names(decl_vals)[which.max(abs(decl_vals))]
    piv_r <- decl_exact[[pk]]
    decl_pivot <- if (!is.null(target$declared_base) && pk %in% names(target$declared_base)) {
      unname(target$declared_base[[pk]]) * target$declared_scale
    } else {
      unname(decl_vals[[pk]])
    }
    decl_dir <- setNames(vapply(decl_exact, function(r) .rat_to_double(.rat_div(r, piv_r)), numeric(1)), names(decl_exact))
  } else if (!is.null(target$declared_base) && length(target$declared_base)) {
    decl <- target$declared_base[order(names(target$declared_base))]
    base_piv <- unname(decl[which.max(abs(decl))])
    decl_dir <- decl / base_piv
    decl_pivot <- target$declared_scale * base_piv
  }
  piece <- list(label = lhs, kind = kind, parameter = label, component = target$component,
                direction = target$weights / pivot, groups = groups,
                range = range, inclusive = inclusive,
                pivot = pivot, target = target,
                raw_range = raw_range, raw_inclusive = raw_inclusive,
                orig_range = orig_range, orig_inclusive = orig_inclusive,
                lo_bound = lo_bound, hi_bound = hi_bound,
                const_offset = const_offset,
                pos_pivot = pos_pivot, pos_range = pos_range, pos_inclusive = pos_inclusive,
                declared_pivot = decl_pivot, declared_direction = decl_dir,
                declared_exact = decl_exact)
  if (point) {
    result <- .point_evidence(a, target, orig_bounds, conditional, method, control, label,
                              offset = const_offset)
    if (is.null(target$gate)) piece$groups <- result$contributors
    piece$event <- result$event
    piece$score <- -result$log_bf
    piece$diagnostics <- result$diagnostics
    piece$prior_density <- result$prior_density
    piece$posterior_density <- result$posterior_density
    piece$method <- method
    piece$label <- paste(terms[1L], "=", terms[2L])
    piece$complement <- paste(terms[1L], "!=", terms[2L])
    piece$negated <- op[1L] == "!="
  } else {
    # Evaluate posterior draw membership using exact signed affine residuals on
    # continuous draws while preserving canonical forward projection on structural atoms.
    eval_bound <- function(z0, bnd, side) {
      off <- .offset_parts_norm(bnd$offset)
      at <- bnd$at
      inc <- isTRUE(bnd$inc)
      is_atom <- as.logical(z0$atom)
      v0 <- as.numeric(z0$values)
      out <- logical(length(v0))
      has_we <- .has_weight_err(target)
      w_act <- if (is.null(target$cases)) {
        nz_w <- target$weights != 0 | (if (is.null(target$weights_err)) FALSE else target$weights_err != 0)
        target$weights[nz_w]
      } else numeric(0)
      can_raw <- is.null(target$cases) && length(w_act) > 0L &&
        all(names(w_act) %in% names(a$fit$model$groups)) &&
        (is.null(a$fit$model$aliases) || !any(names(w_act) %in% names(a$fit$model$aliases)))
      raw_mat <- NULL
      if (any(is_atom)) {
        ai <- which(is_atom)
        if (has_we && can_raw) {
          raw_mat <- as.matrix(BayesTools::bt_samples(a$fit$population, names(w_act), event = z0$event))
          w_exps <- .target_weight_exp(target)[names(w_act)]
          ws_raw <- unlist(w_exps, use.names = FALSE)
          idx_raw <- rep(seq_along(w_act), lengths(w_exps))
          out[ai] <- vapply(ai, function(r) {
            d <- .exact_sum_prods(c(ws_raw, off$w, -1), c(raw_mat[r, idx_raw], off$x, at))
            if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
          }, logical(1))
        } else if (has_we && !is.null(target$cases) && !isTRUE(target$logged) && target$power == 1L) {
          w_exp <- .target_weight_exp(target, 1L)
          raw_a <- z0$raw[ai]
          out[ai] <- vapply(raw_a, function(rv) {
            d <- .exact_sum_prods(c(w_exp, off$w, -1), c(rep(rv, length(w_exp)), off$x, at))
            if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
          }, logical(1))
        } else {
          z_off <- if (length(off$w)) .project_target(a, target, conditional, offset = off) else z0
          va <- as.numeric(z_off$values)[ai]
          out[ai] <- if (side == "lower") (va > at | (inc & va == at)) else (va < at | (inc & va == at))
        }
      }
      if (any(!is_atom)) {
        ci <- which(!is_atom)
        vc <- v0[ci]
        rhs <- -.exact_sum_prods(c(off$w, -1), c(off$x, at))
        res_c <- if (side == "lower") (vc > rhs | (inc & vc == rhs)) else (vc < rhs | (inc & vc == rhs))
        need_refine <- length(off$w) > 0L || has_we || (can_raw && length(w_act) > 1L)
        if (need_refine) {
          if (can_raw && length(w_act) > 1L) {
            if (is.null(raw_mat)) {
              raw_mat <- as.matrix(BayesTools::bt_samples(a$fit$population, names(w_act), event = z0$event))
            }
            row_mag <- as.numeric(abs(raw_mat[ci, , drop = FALSE]) %*% abs(unname(w_act)))
            near <- abs(vc - rhs) <= 32 * .Machine$double.eps * pmax(abs(vc), abs(rhs), row_mag)
          } else {
            near <- abs(vc - rhs) <= 32 * .Machine$double.eps * pmax(abs(vc), abs(rhs))
          }
          if (any(near)) {
            ni <- which(near)
            rows_n <- ci[ni]
            if (!is.null(target$cases)) {
              w_exp <- .target_weight_exp(target, 1L)
              n_we <- length(w_exp)
              raw_n <- z0$raw[rows_n]
              if (!isTRUE(target$logged) && target$power == 2L) {
                split_c <- 134217729
                ws_sq <- c(w_exp, w_exp, off$w, -1)
                for (k in seq_along(ni)) {
                  rv <- raw_n[k]
                  p2 <- rv * rv
                  cr <- split_c * rv; rh <- cr - (cr - rv); rl <- rv - rh
                  e2 <- ((rh * rh - p2) + 2 * rh * rl) + rl * rl
                  if (!is.finite(e2)) e2 <- 0
                  d <- .exact_sum_prods(ws_sq, c(rep(p2, n_we), rep(e2, n_we), off$x, at))
                  res_c[ni[k]] <- if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
                }
              } else if (!isTRUE(target$logged) && target$power == 1L) {
                ws_sc <- c(w_exp, off$w, -1)
                for (k in seq_along(ni)) {
                  d <- .exact_sum_prods(ws_sc, c(rep(raw_n[k], n_we), off$x, at))
                  res_c[ni[k]] <- if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
                }
              } else {
                ws_sc <- c(w_exp, off$w, -1)
                for (k in seq_along(ni)) {
                  lv <- log(raw_n[k])
                  d <- .exact_sum_prods(ws_sc, c(rep(lv, n_we), off$x, at))
                  res_c[ni[k]] <- if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
                }
              }
            } else if (can_raw) {
              if (is.null(raw_mat)) {
                raw_mat <- as.matrix(BayesTools::bt_samples(a$fit$population, names(w_act), event = z0$event))
              }
              w_exps <- .target_weight_exp(target)[names(w_act)]
              ws_raw <- c(unlist(w_exps, use.names = FALSE), off$w, -1)
              idx_raw <- rep(seq_along(w_act), lengths(w_exps))
              for (k in seq_along(ni)) {
                d <- .exact_sum_prods(ws_raw, c(raw_mat[rows_n[k], idx_raw], off$x, at))
                res_c[ni[k]] <- if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
              }
            } else if (length(off$w) > 0L) {
              for (k in seq_along(ni)) {
                d <- .exact_sum_prods(c(1, off$w, -1), c(vc[ni[k]], off$x, at))
                res_c[ni[k]] <- if (side == "lower") (d > 0 || (inc && d == 0)) else (d < 0 || (inc && d == 0))
              }
            }
          }
        }
        out[ci] <- res_c
      }
      out
    }
    z <- .project_target(a, target, conditional, offset = 0)
    if (length(op) == 2L) {
      same_off <- identical(lo_bound$offset, hi_bound$offset)
      if (!leaf) {
        mass <- if (same_off) {
          .prior_partition_masses(a, target, c(lo_bound$at, hi_bound$at), conditional,
                                  offset = lo_bound$offset)
        } else {
          sp_lo <- list(weights = target$weights, weight_err = target$weights_err,
                        target = target, at = lo_bound$at,
                        offset = lo_bound$offset, flip = FALSE)
          sp_hi <- list(weights = target$weights, weight_err = target$weights_err,
                        target = target, at = hi_bound$at,
                        offset = hi_bound$offset, flip = FALSE)
          .prior_partition_masses(a, target, numeric(0), conditional,
                                  boundary_specs = list(sp_lo, sp_hi))
        }
        sel <- c(FALSE, lo_bound$inc, TRUE, hi_bound$inc, FALSE)
        p <- sum(mass[sel])
        p_comp <- sum(mass[!sel])
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- eval_bound(z, lo_bound, "lower") & eval_bound(z, hi_bound, "upper")
      other <- paste0("not (", lhs, ")")
    } else {
      if (!leaf) {
        mass <- .prior_partition_masses(a, target, orig_bounds, conditional, offset = const_offset)
        p <- if (startsWith(op, ">")) mass[3L] else mass[1L]
        p_comp <- if (startsWith(op, ">")) mass[1L] else mass[3L]
        if (endsWith(op, "=")) p <- p + mass[2L] else p_comp <- p_comp + mass[2L]
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- if (startsWith(op, ">")) eval_bound(z, lo_bound, "lower") else eval_bound(z, hi_bound, "upper")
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

.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = "BayesTools_hypothesis_statement", call = NULL))
}

.common_pivot_exp_fn <- function(parts, use_decl) {
  first <- parts[[1L]]
  if (use_decl && !is.null(first$declared_exact) && length(first$declared_exact)) {
    vals <- vapply(first$declared_exact, .rat_to_double, numeric(1))
    pk <- names(vals)[which.max(abs(vals))]
    return(function(p) {
      if (!is.null(p$target$declared_exp) && pk %in% names(p$target$declared_exp)) {
        return(p$target$declared_exp[[pk]])
      }
      if (!is.null(p$target$declared_base) && pk %in% names(p$target$declared_base)) {
        return(unname(p$target$declared_base[[pk]]) * p$target$declared_scale)
      }
      .rat_to_double(p$declared_exact[[pk]])
    })
  }
  if (use_decl) {
    if (!is.null(first$target$declared_exp) && length(first$target$declared_exp)) {
      leads <- vapply(first$target$declared_exp, function(e) e[length(e)], numeric(1))
      pk <- names(leads)[which.max(abs(leads))]
      return(function(p) {
        if (!is.null(p$target$declared_exp) && pk %in% names(p$target$declared_exp)) {
          return(p$target$declared_exp[[pk]])
        }
        p$declared_pivot
      })
    }
    return(function(p) p$declared_pivot)
  }
  pk <- names(first$target$weights)[which.max(abs(first$target$weights))]
  function(p) {
    if (!is.null(p$target$weight_exp) && pk %in% names(p$target$weight_exp)) {
      return(p$target$weight_exp[[pk]])
    }
    unname(p$target$weights[[pk]])
  }
}

.same_target_direction <- function(a, b) {
  same_decl <- if (!is.null(a$declared_exact) && !is.null(b$declared_exact)) {
    .rat_proportional(a$declared_exact, b$declared_exact)
  } else {
    !is.null(a$declared_direction) && !is.null(b$declared_direction) &&
      identical(a$declared_direction, b$declared_direction)
  }
  list(ok = identical(a$direction, b$direction) || same_decl, declared = same_decl)
}

.test_partition <- function(pieces, pairwise, ctx = NULL, conditional = TRUE) {
  ref <- pieces[[1L]]
  for (i in seq_along(pieces)) {
    a <- pieces[[i]]
    if (a$kind == "full" || isTRUE(a$negated) || isTRUE(a$logical)) .hypothesis_invalid("Use disjoint points and regions.")
    if (!.same_target_direction(a, ref)$ok || !setequal(a$groups, ref$groups) ||
        (!is.null(a$event) && !is.null(ref$event) && !identical(a$event, ref$event))) {
      .hypothesis_invalid("Compare hypotheses on the same target and inclusion event.")
    }
    for (j in seq_len(i - 1L)) {
      b <- pieces[[j]]
      separated <- function(left, right) {
        use_decl <- .same_target_direction(left, right)$declared
        piv_fn <- .common_pivot_exp_fn(list(left, right), use_decl)
        p_l_exp <- piv_fn(left)
        p_r_exp <- piv_fn(right)
        p_l_s <- p_l_exp[length(p_l_exp)]
        p_r_s <- p_r_exp[length(p_r_exp)]
        ub_l <- if (p_l_s < 0) left$lo_bound else left$hi_bound
        lb_r <- if (p_r_s < 0) right$hi_bound else right$lo_bound
        if (is.null(ub_l) || is.null(lb_r)) return(FALSE)
        at_l <- ub_l$at; inc_l <- ub_l$inc; off_l <- ub_l$offset
        at_r <- lb_r$at; inc_r <- lb_r$inc; off_r <- lb_r$offset
        ol_p <- .offset_parts_norm(off_l)
        or_p <- .offset_parts_norm(off_r)
        num_l <- -.exact_sum_prods(c(ol_p$w, -1), c(ol_p$x, at_l))
        num_r <- -.exact_sum_prods(c(or_p$w, -1), c(or_p$x, at_r))
        q_l <- num_l / p_l_s
        q_r <- num_r / p_r_s
        if (!is.finite(q_l) || !is.finite(q_r) ||
            (num_l != 0 && q_l == 0) || (num_r != 0 && q_r == 0)) {
          .hypothesis_invalid("Hypothesis bounds are outside representable floating-point range.")
        }
        b_l <- list(at = at_l, offset = off_l, piv = p_l_s, piv_exp = p_l_exp)
        b_r <- list(at = at_r, offset = off_r, piv = p_r_s, piv_exp = p_r_exp)
        cmp <- .exact_boundary_cmp(b_l, b_r)
        if (left$kind == "point" || right$kind == "point" || identical(p_l_exp, p_r_exp)) {
          return(cmp < 0 || (cmp == 0 && !(inc_l && inc_r)))
        }
        scale_q <- max(abs(q_l), abs(q_r))
        tol_q <- if (scale_q == 0) 0 else 8 * .Machine$double.eps * scale_q
        if (cmp < 0 && q_l < q_r - tol_q) return(TRUE)
        if (cmp > 0 && q_l > q_r + tol_q) return(FALSE)
        # Within a few ULPs across distinct pivots: verify disjointness on
        # neighboring doubles AND check continuous prior mass on any positive
        # sub-ULP overlap interval (b_r, b_l).
        ulp_of <- function(u) {
          if (u == 0) .Machine$double.xmin else max(2^(-1074), 2^(floor(log2(abs(u))) - 52))
        }
        u_grid <- unique(c(
          q_l, q_r, 0.5 * (q_l + q_r),
          q_l + (-4:4) * ulp_of(q_l),
          q_r + (-4:4) * ulp_of(q_r)
        ))
        in_piece <- function(pk, p_exp, u) {
          lb <- pk$lo_bound
          ub <- pk$hi_bound
          p_s <- p_exp[length(p_exp)]
          n_pe <- length(p_exp)
          check_side <- function(bnd, is_lower) {
            if (is.null(bnd)) return(rep(TRUE, length(u)))
            off <- .offset_parts_norm(bnd$offset)
            if (!length(off$w) && n_pe == 1L) {
              v <- p_s * u
              if (any(!is.finite(v))) {
                .hypothesis_invalid("Hypothesis bounds are outside representable floating-point range.")
              }
              return(if (is_lower) (v > bnd$at | (bnd$inc & v == bnd$at))
                     else (v < bnd$at | (bnd$inc & v == bnd$at)))
            }
            vapply(u, function(ui) {
              if (!is.finite(p_s * ui)) {
                .hypothesis_invalid("Hypothesis bounds are outside representable floating-point range.")
              }
              d <- .exact_sum_prods(c(p_exp, off$w, -1), c(rep(ui, n_pe), off$x, bnd$at))
              if (is_lower) d > 0 || (bnd$inc && d == 0) else d < 0 || (bnd$inc && d == 0)
            }, logical(1))
          }
          check_side(lb, TRUE) & check_side(ub, FALSE)
        }
        if (any(in_piece(left, p_l_exp, u_grid) & in_piece(right, p_r_exp, u_grid))) return(FALSE)
        if (!is.null(ctx) && !is.null(ref$target)) {
          if (is.null(left$target$cases)) {
            w_l <- left$target$weights
            pk_w <- names(w_l)[which.max(abs(w_l))]
            wl_exp <- .target_weight_exp(left$target)[[pk_w]]
            wr_exp <- .target_weight_exp(right$target)[[pk_w]]
            wl_p <- wl_exp[length(wl_exp)]
            wr_p <- wr_exp[length(wr_exp)]
            cmp_w <- .exact_boundary_cmp(
              list(at = at_l, offset = off_l, piv = wl_p, piv_exp = wl_exp),
              list(at = at_r, offset = off_r, piv = wr_p, piv_exp = wr_exp)
            )
            pos_t <- if (wl_p < 0) .negate_target(left$target) else left$target
            flip_r <- wr_p < 0
            flip_l <- wl_p < 0
          } else {
            cmp_w <- cmp
            pos_t <- if (p_l_s < 0) .negate_target(left$target) else left$target
            flip_r <- p_r_s < 0
            flip_l <- p_l_s < 0
          }
          if (cmp_w > 0) {
            sp_r <- list(weights = right$target$weights, weight_err = right$target$weights_err,
                         target = right$target, at = at_r,
                         offset = off_r, flip = flip_r)
            sp_l <- list(weights = left$target$weights, weight_err = left$target$weights_err,
                         target = left$target, at = at_l,
                         offset = off_l, flip = flip_l)
            p_ov <- .prior_partition_masses(ctx, pos_t, numeric(0), conditional,
                                            separate_atoms = TRUE,
                                            boundary_specs = list(sp_r, sp_l))$continuous[3L]
            if (is.finite(p_ov) && p_ov > 16 * .Machine$double.eps) return(FALSE)
          }
        }
        TRUE
      }
      if (!separated(a, b) && !separated(b, a)) .hypothesis_invalid("The specified hypotheses overlap.")
    }
  }
  reg_idx <- which(vapply(pieces, function(p) !is.null(p$indicator), logical(1)))
  if (length(reg_idx) > 1L) {
    hits_post <- Reduce(`+`, lapply(pieces[reg_idx], function(p) as.integer(p$indicator)))
    if (any(hits_post > 1L)) .hypothesis_invalid("The specified hypotheses overlap.")
  }
  if (!is.null(ctx) && !is.null(ref$target)) {
    is_linear <- is.null(ref$target$cases)
    eval_w <- list()
    eval_off <- list()
    atom_lo_slot <- integer(length(pieces))
    atom_hi_slot <- integer(length(pieces))
    if (is_linear) {
      for (k in seq_along(pieces)) {
        pk <- pieces[[k]]
        if (!is.null(pk$lo_bound)) {
          eval_w[[length(eval_w) + 1L]] <- pk$target$weights
          eval_off[[length(eval_off) + 1L]] <- pk$lo_bound$offset
          atom_lo_slot[k] <- length(eval_w)
        }
        if (!is.null(pk$hi_bound)) {
          if (!is.null(pk$lo_bound) && identical(pk$lo_bound$offset, pk$hi_bound$offset)) {
            atom_hi_slot[k] <- atom_lo_slot[k]
          } else {
            eval_w[[length(eval_w) + 1L]] <- pk$target$weights
            eval_off[[length(eval_off) + 1L]] <- pk$hi_bound$offset
            atom_hi_slot[k] <- length(eval_w)
          }
        }
      }
    }
    atoms <- .prior_partition_masses(
      ctx, ref$target, numeric(0), conditional, separate_atoms = TRUE,
      eval_weights = if (is_linear && length(eval_w)) eval_w else NULL,
      eval_offsets = if (is_linear && length(eval_off)) eval_off else NULL
    )$atoms
    for (atom in atoms) {
      hits <- vapply(seq_along(pieces), function(k) {
        pk <- pieces[[k]]
        ok_lo <- .atom_satisfies_bound(atom, pk$target, pk$lo_bound, atom_lo_slot[k], is_linear, "lower")
        ok_hi <- .atom_satisfies_bound(atom, pk$target, pk$hi_bound, atom_hi_slot[k], is_linear, "upper")
        ok_lo && ok_hi
      }, logical(1))
      if (sum(hits) > 1L) .hypothesis_invalid("The specified hypotheses overlap.")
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
        .hypothesis_invalid("The region scores need aligned posterior draws.")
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
  if (left$kind == "full" && right$kind == "full") .hypothesis_invalid("Both sides are unconstrained.")
  if (left$kind != "full" && !right$kind %in% c("full", "others") &&
      (!.same_target_direction(left, right)$ok || !setequal(left$groups, right$groups))) {
    .hypothesis_invalid("Compare the same target and inclusion event.")
  }
  target <- if (left$kind == "full") right else left
  members <- if (right$kind == "others") right$members else list(right)
  parts <- c(list(left), members)
  points <- Filter(function(part) part$kind == "point", parts)
  point <- if (length(points)) points[[1L]] else right
  diagnostics <- do.call(rbind, unname(lapply(points, function(part) part$diagnostics)))
  notes <- unique(diagnostics$warnings[nzchar(diagnostics$warnings)])
  list(log_bf = left$score - right$score, parameter = target$parameter, component = target$component,
       method = if (point$kind == "point") {
         indirect <- !left$kind %in% c("full", "others") && !right$kind %in% c("full", "others")
         paste0(if (indirect) "transitive ", "Savage-Dickey (", point$method, ")")
       } else if ("unconstrained" %in% c(left$label, right$label)) "encompassing prior" else "prior-posterior odds",
       error = .evidence_error_pct(left, right),
       groups = target$groups, event = target$event, alternative = left$label, null = right$label,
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
  sides <- BayesTools::bt_tokens(statement, "\\s+vs\\s+")$terms
  operands <- lapply(sides, function(x) BayesTools::bt_tokens(x, "(<=|>=|==|!=|=|<|>)"))
  bare <- unique(unlist(lapply(operands, function(x) x$terms), use.names = FALSE))
  clean <- gsub("__xXx__", ":", sub("^(mu_|scale:|log_tau_)", "", bare), fixed = TRUE)
  which_term <- which(clean %in% terms)
  if (length(which_term) != 1L) return(NULL)
  name <- bare[which_term]
  requested <- .target(object, name, standardized, component = component, keep_reference = TRUE)
  labels <- rownames(requested$weights)
  if (!length(labels)) return(NULL)
  replacement <- sub("^[^[]+", name, labels)
  values <- vapply(replacement, function(label) {
    comparisons <- vapply(operands, function(part) {
      tokens <- part$terms
      tokens[tokens == name] <- label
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
                            component, parameter, pairwise) {
  parts <- BayesTools::bt_tokens(statement, "\\s+vs\\s+")$terms
  if (length(parts) == 2L && grepl("!=", parts[1L], fixed = TRUE) &&
      identical(gsub("\\s", "", sub("!=", "=", parts[1L], fixed = TRUE)), gsub("\\s", "", parts[2L]))) {
    parts <- parts[2L]
  }
  pieces <- lapply(parts, function(x) {
    .test_piece(object, x, standardized, conditional, method, control, component, parameter)
  })
  if (length(pieces) > 2L) return(.test_partition(pieces, pairwise, .inference_context(object), conditional))
  first <- pieces[[1L]]
  if (length(pieces) == 1L) {
    if (first$kind == "full") .hypothesis_invalid("Supply a point or region.")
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
  .inference_context(object)
  .flag(standardized, "standardized_coefficients")
  .flag(conditional, "conditional")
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
  run <- function(statement) {
    .test_statement(object, statement, standardized, conditional, method, control, component, parameter, pairwise)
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
  format_rows <- function(tests) {
    .format_tests(tests, conditional, logBF, BF01, densities, probabilities, methods)
  }
  main <- format_rows(do.call(c, unname(lapply(batches, "[[", "tests"))))
  pairs <- do.call(c, unname(lapply(batches, "[[", "pairs")))
  if (length(pairs)) attr(main, "pairwise") <- format_rows(pairs)
  main
}

.format_tests <- function(tests, conditional, logBF, BF01, densities, probabilities, methods) {
  column <- function(id, fallback = NA_real_) {
    vapply(tests, function(result) if (is.null(result[[id]])) fallback else result[[id]],
           fallback, USE.NAMES = FALSE)
  }
  table <- data.frame(component = column("component", ""), parameter = column("parameter", ""),
                      warning = column("warning", NA_character_), Alternative = column("alternative", ""), Null = column("null", ""))
  log_values <- column("log_bf") * if (BF01) -1 else 1
  label <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  table[[label]] <- if (logBF) log_values else exp(log_values)
  table$BF <- table[[label]]
  table$BF_error <- column("error")
  if (densities) {
    table$prior_density <- column("prior_density")
    table$posterior_density <- column("posterior_density")
  }
  if (probabilities) {
    for (field in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      table[[field]] <- column(field)
    }
  }
  if (methods) table$method <- column("method", "")
  attr(table, "bf_label") <- label
  attr(table, "raw_log_BF") <- column("log_bf")
  attr(table, "raw_BF") <- exp(column("log_bf"))
  attr(table, "density_rows") <- unname(lapply(tests, function(x) x$diagnostics))
  attr(table, "density_diagnostics") <- do.call(rbind, attr(table, "density_rows"))
  if (conditional) {
    attr(table, "footnotes") <- vapply(tests, function(test) {
      if (is.null(test$event)) return("")
      text <- if (length(test$groups) == 1L) "its inclusion" else "inclusion of at least one of the contributing terms"
      sprintf("%s: conditional on %s (posterior probability %.3f).",
              paste(test$groups, collapse = ", "), text, mean(test$event))
    }, "", USE.NAMES = FALSE)
  }
  class(table) <- c("BayesTools_hypothesis_BF","data.frame")
  table
}

# A row may contribute no likelihood-aware ordinate, one point, or both
# sides of a comparison. Preserve that grouping on repeated row indices.
`[.BayesTools_hypothesis_BF` <- function(x, i, j, ..., drop) {
  count <- nargs() - !missing(drop)
  result <- NextMethod("[")
  if (!is.data.frame(result)) return(result)
  rows <- seq_len(nrow(x))
  if (count > 2L && !missing(i)) {
    if (is.character(i)) names(rows) <- rownames(x)
    rows <- unname(rows[i])
  }
  label <- attr(x, "bf_label", exact = TRUE)
  has_bf <- any(c("BF", label) %in% names(result))
  attr(result, "bf_label") <- if (has_bf) label
  for (field in c("raw_BF", "raw_log_BF")) {
    attr(result, field) <- if (has_bf) attr(x, field, exact = TRUE)[rows]
  }
  records <- attr(x, "density_rows", exact = TRUE)[rows]
  attr(result, "density_rows") <- records
  attr(result, "density_diagnostics") <- do.call(rbind, records)
  attr(result, "footnotes") <- attr(x, "footnotes", exact = TRUE)[rows]
  if (!identical(rows, seq_len(nrow(x)))) attr(result, "pairwise") <- NULL
  result
}

as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL, optional = FALSE, ...) {
  .no_dots(...)
  # Preserve the short BF selector on the hypothesis object. A plain frame
  # exports only the oriented column and includes requested pairwise rows.
  frame <- function(table, component) {
    n <- nrow(table)
    columns <- unclass(table)
    attributes(columns) <- list(names = names(columns))
    label <- attr(table, "bf_label", exact = TRUE)
    if ("BF" %in% names(columns) && length(label) && !label %in% names(columns)) {
      names(columns)[names(columns) == "BF"] <- label
    } else columns[["BF"]] <- NULL
    names(columns) <- sub("^log_BF", "logBF", names(columns))
    if ("component" %in% names(columns)) columns$component <- rep(component, n)
    as.data.frame(columns, optional = optional, stringsAsFactors = FALSE)
  }
  out <- frame(x, "hypothesis")
  pairwise <- attr(x, "pairwise", exact = TRUE)
  if (!is.null(pairwise)) out <- rbind(out, frame(pairwise, "hypothesis/pairwise"))
  rownames(out) <- row.names
  out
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

hypothesis_quantities <- function(object, ...) UseMethod("hypothesis_quantities")
hypothesis_quantities.brma <- function(object, transform_scaled = NULL, ...) {
  a <- .inference_context(object)
  .no_dots(...)
  if (is.null(transform_scaled)) transform_scaled <- TRUE
  standardized <- !.flag(transform_scaled, "transform_scaled")
  nonlinear <- !standardized && !is.null(a$scale) && any(bt_basis(a$scale)[1L, -1L] != 0)
  random <- intersect(c("rho", a$mv$structure$cor_id), names(a$fit$model$priors))
  if (!standardized) random <- random[!vapply(random, function(id) .transformed_correlation(a, id), logical(1))]
  component_ids <- unlist(lapply(a$component_scale$roots, function(root) {
    unique(sub("\\[[0-9]+\\]$", "", root$ids))
  }), use.names = FALSE)
  terms <- unique(c(a$design$terms, if (!nonlinear && is.null(a$component_scale)) "tau", random, component_ids,
                    if (length(setdiff(a$scale$terms, "intercept"))) {
    paste0("log_tau_", setdiff(unique(a$scale$terms), "intercept"))
  }))
  result <- lapply(terms, function(term) {
    alias <- if (term == "intercept") {
      if (a$has_mods) "intercept" else "mu"
    } else term
    scale <- startsWith(term, "log_tau_")
    target <- .target(object, term, standardized, component = if (scale) "scale" else if (term %in% random) "random" else "mods")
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
    names <- paste(methods, collapse = ", ")
    data.frame(alias = alias, parameter = if (term %in% c("tau", random)) term else {
      if (term == "intercept" && !a$has_mods) "mu" else paste0(design$prefix, "_", gsub(":", "__xXx__", target$term))
    }, component = target$component, term = target$term, bracket = bracket, point_test = point,
    direction_test = point, contrast_test = if (bracket) point else NA,
    point_test_methods = if (point) names else "",
    contrast_test_methods = if (!bracket) NA_character_ else if (point) names else "",
    reason = if (point && !all(available)) {
      paste("Only available levels:", paste(rownames(map)[available], collapse = ", "))
    } else if (point) "" else if (!is.null(target$defined) && !any(target$defined)) {
      "The correlation is undefined in every retained state."
    } else "No supported atom-free conditional law.")
  })
  extra <- setdiff(.scalar_catalog(a), terms)
  for (name in extra) {
    t <- tryCatch(.scalar_target(a, name, standardized), RoBMA_density_method_unavailable = function(e) NULL,
                  BayesTools_linear_target_unavailable = function(e) NULL)
    if (is.null(t)) next
    cont <- any(vapply(t$cases, function(s) {
      s$include && (!s$fixed || any(s$scale_shift$prior$sd > 0))
    }, logical(1)))
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    nested_nonbeta <- any(vapply(t$cases, function(s) {
      length(s$additional) > 0L && is.null(.extract_beta_shapes(c(list(s$split, s$secondary), s$additional)))
    }, logical(1)))
    if (any(vapply(t$cases, function(s) !is.null(s$exchange), logical(1)))) {
      methods <- c("KDE","normal")
    }
    point <- cont && !nested_nonbeta
    selector <- if (t$component == "random" && grepl(": ", name, fixed = TRUE)) paste0("(mu) ", name) else name
    result[[length(result) + 1L]] <- data.frame(alias = name, parameter = selector, component = t$component,
      term = name, bracket = FALSE, point_test = point, direction_test = cont, contrast_test = NA,
      point_test_methods = if (point) paste(methods, collapse = ", ") else "",
      contrast_test_methods = NA_character_, reason = if (nested_nonbeta) "Only regions are available for this nested variance allocation." else if (cont) "" else "The quantity is fixed.")
  }
  do.call(rbind, result)
}
