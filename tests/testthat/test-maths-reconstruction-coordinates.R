test_that("fitted reconstruction preserves the order of both innovation vectors", {
  # Distinct lower triangular roots fix the coordinates, even when a
  # permutation of the innovations would leave the covariance unchanged.
  L_V <- rbind(c(.6, 0), c(.2, .4))
  L_G <- rbind(c(.5, 0), c(-.1, .3))
  V <- tcrossprod(L_V)
  G <- tcrossprod(L_G)
  eps <- diag(4)
  w <- matrix(1, 4, 1)
  scales <- matrix(1, 4, 2)
  loc <- matrix(0, 4, 2)
  e <- eps[, 1:2] %*% t(L_V)
  u <- eps[, 3:4] %*% t(L_G)

  retained <- .Call(C_rm_reconstruct_retained, 2L, list(G), w, scales, eps[, 3:4])
  expect_equal(retained, u, tolerance = 1e-12)
  out <- .Call(C_rm_reconstruct_sampling, V, numeric(2), list(G), w, list(scales),
               0L, loc, eps[, 1:2], eps[, 3:4], TRUE)
  # At zero observed residual, subtract the projection on the simulated sum.
  expect_equal(out$e, e - (e + u) %*% solve(V + G, V), tolerance = 1e-12)
})
