.test_tail_lanes <- function(locations, offset = 0, inverse_sd = -1,
                             last = 0.1, step = 0.9) {
  .Call("RoBMA_selnorm_tail_lanes_check", as.double(locations), as.double(offset),
        as.double(inverse_sd), as.double(last), as.double(step), PACKAGE = "RoBMA")
}

# The lane checks of one probe result. Returns the failed checks as text naming
# `cell`, and character() when all hold, so a grid of probes can collect every
# cell and make one expectation. `...` are further named logical checks of the
# cell.
.tail_lane_failures <- function(result, count, cell, ...) {
  checks <- c(
    avx2_availability   = identical(is.null(result$avx2), !result$avx2_available),
    avx512_availability = identical(is.null(result$avx512), !result$avx512_available),
    ...
  )
  for (lane in c("avx2", "avx512", "automatic")) {
    if (!is.null(result[[lane]])) checks[[paste0(lane, "_guards")]] <- isTRUE(result[[lane]]$guards)
  }
  if (result$avx2_available && result$avx512_available) {
    checks[["avx512_equals_avx2"]] <- identical(result$avx512, result$avx2)
  }
  expected <- if (result$avx512_available && count >= 8L) {
    result$avx512
  } else if (result$avx2_available) {
    result$avx2
  } else {
    NULL
  }
  if (!is.null(expected)) checks[["automatic_equals_selected_lane"]] <- identical(result$automatic, expected)
  if (all(checks)) character() else paste(cell, names(checks)[!checks])
}

# One expectation over the failures collected from a whole grid of cells.
.expect_no_lane_failures <- function(failures) {
  expect_true(length(failures) == 0L,
              info = paste(c(paste(length(failures), "failed lane checks, first:"),
                             utils::head(failures, 5L)), collapse = "\n"))
}

.test_tail_lane_agreement <- function(result, count) {
  .expect_no_lane_failures(.tail_lane_failures(result, count, paste(count, "locations")))
}

test_that("direct tail lanes preserve finite values and scalar accuracy", {
  locations <- seq(-37, 37, length.out = 20001)
  result <- .test_tail_lanes(locations)
  .test_tail_lane_agreement(result, length(locations))
  reference <- pnorm(locations, lower.tail = FALSE)
  expect_lt(max(abs(result$automatic$tail - reference) / reference), 1e-14)
  expect_lt(max(abs(result$scalar - reference) / reference), 1e-14)
  expect_lt(max(abs(result$automatic$tail - result$scalar) / reference), 1e-14)
  expect_true(result$automatic$valid)
})

test_that("tail lane blocks and remainders preserve boundary values", {
  cuts <- c(0.67448975, sqrt(32), 37.5193)
  # Exact cuts and close values on both sides, rotated across lane positions.
  scores <- c(0, -0, cuts, -cuts, cuts * (1 - 1e-15), cuts * (1 + 1e-15),
              -cuts * (1 - 1e-15), -cuts * (1 + 1e-15))
  failures <- character()
  for (count in c(0:17, 31L, 63L, 127L)) {
    for (phase in 0:7) {
      locations <- rep(scores, length.out = count + phase)[seq_len(count) + phase]
      result <- .test_tail_lanes(locations)
      failures <- c(failures, .tail_lane_failures(
        result, count, paste0("count ", count, " phase ", phase),
        tail_length       = length(result$automatic$tail) == count,
        normalizer_length = length(result$automatic$normalizers) == count
      ))
    }
  }
  .expect_no_lane_failures(failures)
})

test_that("mixed nonfinite lanes preserve classifications and validation", {
  scores <- c(NaN, Inf, -Inf, 0, -0, 1e300, -1e300, 0.2, 8, -8)
  failures <- character()
  for (phase in 0:7) {
    locations <- rep(scores, length.out = 17 + phase)[seq_len(17) + phase]
    for (offset in c(0, Inf, NaN)) {
      result <- .test_tail_lanes(locations, offset)
      both_lanes <- result$avx2_available && result$avx512_available
      failures <- c(failures, .tail_lane_failures(
        result, length(locations), paste0("phase ", phase, " offset ", offset),
        invalid = isFALSE(result$automatic$valid),
        nan_lanes = !both_lanes ||
          identical(is.nan(result$avx2$tail), is.nan(result$avx512$tail)),
        finite_normalizers = !both_lanes ||
          identical(is.finite(result$avx2$normalizers), is.finite(result$avx512$normalizers))
      ))
    }
  }
  .expect_no_lane_failures(failures)
})

test_that("tail lanes agree on cancellation and subnormal rejection", {
  settings <- list(c(1, -1), c(0, 1), c(.Machine$double.xmin / 2, 0))
  failures <- character()
  for (count in c(1L, 7L, 8L, 9L, 15L, 17L, 31L)) {
    for (setting in settings) {
      locations <- rep(c(-40, 40), length.out = count)
      # A single positive score must also reject the zero-base case.
      if (setting[1] == 0) locations <- abs(locations)
      result <- .test_tail_lanes(locations, last = setting[1], step = setting[2])
      failures <- c(failures, .tail_lane_failures(
        result, count, paste0("count ", count, " last ", setting[1], " step ", setting[2]),
        invalid = isFALSE(result$automatic$valid)
      ))
    }
  }
  .expect_no_lane_failures(failures)
})

test_that("private tail lane probe validates shape before evaluation", {
  probe <- function(x, offset = 0, scale = -1, last = 0.1, step = 0.9) {
    .Call("RoBMA_selnorm_tail_lanes_check", x, offset, scale, last, step,
          PACKAGE = "RoBMA")
  }
  expect_error(probe(1L), "numeric vector")
  expect_error(probe(1, offset = c(0, 1)), "one numeric")
  expect_error(probe(1, scale = numeric()), "one numeric")
  expect_error(probe(1, last = TRUE), "one numeric")
})
