test_that("normalizer caching is exact across thresholds, weights, budgets and resets", {
  previous <- RoBMA.get_option("selection.cache_max_bytes")
  on.exit(RoBMA.options(selection.cache_max_bytes = previous), add = TRUE)
  RoBMA.options(selection.cache_max_bytes = 16384)
  V <- matrix(c(.04,.01,.01,.04),2)
  args <- list(c(.1,.2), as.numeric(V), c(.2,.2), 1.96, c(1,.25), c(1,2), c(1,2), c(1,0,512,8192,8,.005,1))
  y <- c(.25,-.2)
  first <- .selection_native(y, args)
  expect_identical(first, .selection_native(y,args))
  info <- selection_cache_info(component = "exact")
  expect_equal(info$hits,1)
  expect_equal(info$misses,1)
  expect_lte(info$allocated_bytes,info$capacity_bytes)
  changed <- args
  changed[[4]] <- changed[[4]] + 1e-10
  expect_false(identical(first, .selection_native(y,changed)))
  changed <- args
  changed[[8]][6] <- 1e-4
  expect_equal(first, .selection_native(y,changed),tolerance = 1e-5)
  expect_equal(selection_cache_info(component="exact")$entries,3)
  expect_equal(selection_cache_info(clear=TRUE,component="exact")$hits,0)
  RoBMA.options(selection.cache_max_bytes=0)
  expect_identical(first,.selection_native(y,args))
  expect_equal(selection_cache_info(component="exact")$entries,0)
})

test_that("retained sampling covariance can cross best publication groups", {
  d <- data.frame(y=c(.25,-.32,.08,.23),study=rep(1:2,each=2),obs=1:4)
  V <- .04*diag(4)+.007
  spec <- selection_model(known_sampling_variance="condition",weight_rule="best",group=study)
  fit <- bselmodel.mv(y,V,data=d,measure="SMD",selection=spec, random=~1|obs,
    steps=.025,prior_effect=prior("point",list(.2)),sample=5L,burnin=10L,adapt=0L,chains=1L,
    seed=30L,silent=TRUE,convergence_checks=NULL)
  a <- .analysis(fit)
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  computed <- .selection_log_norm(a, a$draws, frame$location, frame$cov)
  reference <- vapply(1:5, function(i) {
    miss <- pnorm(qnorm(.975)*sqrt(diag(V)), frame$location[i,], a$draws[i,"tau"])
    sum(vapply(split(miss,d$study),function(p) log1p((a$draws[i,"omega[2]"]-1)*prod(p)),0))
  },0)
  expect_equal(as.numeric(computed), reference, tolerance=1e-5)
})
