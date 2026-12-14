test_that("a stalled chain is visible in the error of posterior odds", {
  # Each chain supplies one half of the conditional observations, interleaved
  # with exclusions. The two chain means of the log odds score are -2 and 2.
  keep <- rep(c(TRUE, FALSE), 400)
  inside <- rep(c(FALSE, TRUE), each = 200)
  left <- list(kind = "region", q = .5, indicator = inside,
               event = keep, chain = rep(1:2, each = 400))
  right <- left
  right$indicator <- !inside
  expect_equal(.evidence_error_pct(left, right), 200)
  expect_equal(.evidence_error_pct(left, left), 0)
  right$chain <- rev(right$chain)
  expect_error(.evidence_error_pct(left, right), "aligned posterior draws")
})

test_that("sorting posterior observations affects precision and leaves odds intact", {
  values <- rep(c(-1, 1), 200)
  run <- function(x) hypothesis(x, "x > 0", parameter = "x", prior = prior("normal", list(0, 1)),
                               density_method = "normal")
  alternate <- run(values)
  clustered <- run(sort(values))
  expect_equal(alternate$BF10, 1)
  expect_equal(clustered$BF10, alternate$BF10)
  expect_equal(alternate$BF_error, 200 / sqrt(399))
  expect_gt(clustered$BF_error, 5 * alternate$BF_error)
})
