test_that("a location gate transports all its coefficients even outside the collapsed graph", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(sampler.joint="location")
  v <- .05^2/.9
  lambda <- 5*.25^2/v
  avg <- sqrt(v/5*(1+lambda)/lambda*log1p(lambda))
  d <- data.frame(g=factor(rep(letters[1:7],each=5)))
  d$y <- rep(c(0,avg,-avg,avg,-avg,avg,-avg),each=5)+rep(c(-.06,.04,0,-.02,.04),7)
  # A constant selection tilt leaves the analytic inclusion probability
  # at one half while exercising the non-Gaussian graph path.
  f <- RoBMA(yi=y,sei=rep(sqrt(v),35),mods=~g,data=d,measure="SMD",
    set_contrast_factor_predictors="treatment",
    prior_effect=prior("point",list(0)),prior_effect_null=NULL,
    prior_mods=prior_factor("normal",list(0,.25),contrast="treatment"),
    prior_mods_null=prior("point",list(0)),
    prior_heterogeneity=prior("point",list(0)),prior_heterogeneity_null=NULL,
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,1))),prior_bias_null=NULL,
    chains=2,sample=1000,adapt=500,burnin=100,seed=421,silent=TRUE,convergence_checks=NULL)
  a <- f$analysis
  expect_true("RoBMA::LocationBlock" %in% names(a$fit$execution$samplers))
  for (states in split(a$events[,"g"],a$chain)) {
    expect_gt(sum(diff(states)!=0),150L)
    expect_lt(abs(mean(states)-.5),.09)
  }
})

test_that("the selection block owns continuous globals including the simplex", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  fit <- function(block) {
    RoBMA.options(sampler.blocks=block)
    bselmodel(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
      steps=c(.025,.05),sample=200,chains=1,adapt=1000,burnin=100,seed=822,
      silent=TRUE,convergence_checks=NULL)
  }
  for (policy in c("slice","slice.coarse")) {
    RoBMA.options(selection.sampler=policy)
    f <- fit(TRUE)
    owners <- f$analysis$fit$execution$samplers
    expect_true(any(vapply(owners,function(s) length(s)==3L && "coefficient1" %in% s,logical(1))))
    expect_false(any(lengths(fit(FALSE)$analysis$fit$execution$samplers)==3L))
    w <- f$analysis$draws[,paste0("omega[",1:3,"]")]
    expect_true(all(w[,1]==1 & w[,2]<=1 & w[,2]>=w[,3] & w[,3]>0))
  }
})

test_that("dormant refreshes respect the fitted gate setting", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  for (enabled in c(FALSE,TRUE)) {
    RoBMA.options(sampler.gates=enabled,sampler.blocks=FALSE,sampler.joint="off",
                  sampler.nested.weights=FALSE)
    f <- RoBMA(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
      sample=100,chains=1,adapt=500,burnin=50,seed=822,silent=TRUE,convergence_checks=NULL)
    details <- attr(selection_sampler_info(fit=f),"details")
    expect_identical(sum(details$redraws)>0,enabled)
  }
})

test_that("structured indicators support both public and graph names", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  for (key in c("mu_x_indicator","bsGate1")) {
    RoBMA.options(sampler.probabilities=key)
    f <- BMA(yi=y,sei=rep(.2,8),mods=~x,data=data.frame(y=1:8/20,x=1:8),measure="SMD",
      prior_mods=prior_regularized("ridge",.3),sample=80,chains=1,adapt=500,burnin=50,
      seed=822,silent=TRUE,convergence_checks=NULL)
    values <- attr(selection_sampler_info(fit=f),"probabilities")[[key]]
    expect_equal(dim(values),c(80L,2L))
    expect_equal(rowSums(values),rep(1,80),tolerance=1e-8)
  }
})

test_that("unchanged finite proposals cannot mask poor correction acceptance", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(sampler.joint="off",selection.coarse_min_acceptance=.9,
                selection.coarse_grid=c(mean=4,variance=.3,log_weight=.15))
  fit <- RoBMA.mv(yi=y,V=matrix(c(.04,.01,.01,.04),2),random=~1|id,
    data=data.frame(y=c(.52,-.04),id=1:2),measure="SMD",
    prior_effect=prior("point",list(.18)),prior_effect_null=NULL,
    prior_heterogeneity=prior("point",list(.12)),prior_heterogeneity_null=NULL,
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,.15)),prior_weights=.02),
    effect_direction="positive",chains=1,sample=500,adapt=2000,burnin=0,
    seed=421,silent=TRUE,parallel=FALSE,convergence_checks=NULL)
  record <- selection_sampler_info(fit=fit)
  expect_equal(record$fallback_samplers,1L)
  expect_equal(record$sampling_proposed,0)
  expect_equal(attr(record,"details")$warm,50)
})

test_that("joint switches respect both likelihood powers and heterogeneity", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  d <- data.frame(g=factor(rep(letters[1:9],each=10)))
  v <- (.015^2+.2^2)/.9
  lambda <- 10*.5^2/v
  center <- sqrt(v/10*(1+lambda)/lambda*log1p(lambda))
  d$y <- rep(c(0,rep(c(center,-center),4)),each=10) +
    rep(as.numeric(scale(qnorm((seq_len(10)-.5)/10)))*sqrt(.015^2+.2^2),9)
  run <- function(se,tau) {
    f <- BMA(yi=y,sei=rep(se,90),weights=rep(.9,90),mods=~g,data=d,measure="SMD",
      set_contrast_factor_predictors="treatment",prior_effect=prior("point",list(0)),prior_effect_null=NULL,
      prior_mods=prior_factor("normal",list(0,.5),contrast="treatment"),
      prior_mods_null=prior("point",list(0)),
      prior_heterogeneity=prior("point",list(tau)),prior_heterogeneity_null=NULL,
      chains=2,sample=800,adapt=250,burnin=100,seed=3,silent=TRUE,convergence_checks=NULL)
    a <- f$analysis
    for (states in split(a$events[,"g"],a$chain)) {
      expect_gt(sum(diff(states)!=0),150L)
      expect_lt(abs(mean(states)-.5),.09)
    }
    mean(a$events[,"g"])
  }
  for (method in c("auto","clustered")) {
    RoBMA.options(sampler.joint=method)
    expect_lt(abs(run(.015,.2)-run(sqrt(.015^2+.2^2),0)),.09)
  }
})

test_that("the global block remains mobile with sparse cumulative weights", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(selection.sampler="slice.coarse",sampler.blocks=TRUE)
  f <- bselmodel(yi=c(.12,.2,-.1,.4,.45,.01,.05,.22),sei=rep(c(.15,.16),4),measure="SMD",
    prior_bias=prior_weightfunction("one-sided",c(.025,.05,.1,.5),wf_cumulative(rep(.1,5))),
    effect_direction="positive",prior_effect=prior("normal",list(0,.35)),
    prior_heterogeneity=prior("normal",list(0,.2),list(0,Inf)),sample=800,chains=2,adapt=500,
    burnin=100,seed=822,silent=TRUE,convergence_checks=NULL)
  a <- f$analysis
  tau <- split(a$draws[,"tau"],a$chain)
  expect_true(all(vapply(tau,function(x) diff(range(x))>.15,TRUE)))
  # Independent prior importance integration (320,000 draws) gives
  # .127885 with MCSE .000259. Include autocorrelation in the fit error.
  ess <- unname(coda::effectiveSize(coda::mcmc.list(lapply(tau,coda::mcmc))))
  expect_gt(ess,100)
  expect_lt(abs(mean(unlist(tau))-.127885),6*sqrt(var(unlist(tau))/ess+.000259^2))
})

test_that("exact branches cannot inflate screened proposal acceptance", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  RoBMA.options(sampler.joint="off",selection.coarse_min_acceptance=.9,
                selection.coarse_grid=c(mean=4,variance=.3,log_weight=.15))
  fit <- RoBMA.mv(yi=y,V=matrix(c(.04,.01,.01,.04),2),random=~1|id,
    data=data.frame(y=c(.52,-.04),id=1:2),measure="SMD",
    prior_effect=prior("point",list(.18)),prior_effect_null=NULL,
    prior_heterogeneity=prior("point",list(.12)),prior_heterogeneity_null=NULL,
    prior_bias=list(prior_weightfunction("one-sided",.025,wf_fixed(c(1,.15)),prior_weights=.03),
                    prior_PET("point",list(.15))),effect_direction="positive",
    chains=1,sample=900,adapt=0,burnin=0,seed=421,silent=TRUE,convergence_checks=NULL)
  report <- selection_sampler_info(fit=fit)
  old <- fit$analysis$draws[,"bias_indicator"]
  changed <- sum(diff(old==2)!=0)
  expect_lte(abs(report$sampling_accepted-changed),1)
  expect_lt(report$sampling_proposed,sum(diff(old)!=0))
})

test_that("a marked domain graph owns its modules in a clean process", {
  d <- data.frame(y=c(.52,-.04),id=1:2)
  f <- bselmodel.mv(y,matrix(c(.04,.01,.01,.04),2),random=~1|id,data=d,measure="SMD",
    prior_effect=prior("normal",list(0,.35)),prior_heterogeneity=prior("point",list(.12)),
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,.15))),effect_direction="positive",
    chains=1,sample=100,adapt=500,burnin=0,seed=421,silent=TRUE,convergence_checks=NULL)
  cluster <- parallel::makePSOCKcluster(1)
  on.exit(parallel::stopCluster(cluster))
  parallel::clusterCall(cluster,function(paths){.libPaths(paths);NULL},.libPaths())
  refit <- parallel::clusterCall(cluster,function(model) {
    g <- BayesTools::bt_fit(model,chains=1,sample=100,adapt=500,burnin=0,seed=421)
    g$execution
  },f$analysis$fit$model)[[1L]]
  expect_identical(refit$modules,f$analysis$fit$execution$modules)
  expect_identical(refit$chains,f$analysis$fit$execution$chains)
})

test_that("a free scale slope participates even with a fixed SD intercept", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options,previous),add=TRUE)
  d <- data.frame(y=c(.12,.2,-.1,.4,.45,.01,.05,.22),se=rep(c(.15,.16),4),x=rep(-1:2,2))
  for (policy in c("slice","slice.coarse")) {
    RoBMA.options(selection.sampler=policy,sampler.blocks=TRUE)
    f <- bselmodel(y,sei=se,data=d,measure="SMD",scale=~x,
      prior_heterogeneity=prior("point",list(.15)),prior_scale=prior("normal",list(0,.35)),
      sample=80,chains=1,adapt=500,burnin=20,seed=822,silent=TRUE,convergence_checks=NULL)
    blocks <- attr(selection_sampler_info(fit=f),"assignments")
    expect_true(any(vapply(blocks,function(s) all(c("scaleB1","coefficient1") %in% s),TRUE)))
  }
})

test_that("free variance sources activate selection blocks with fixed or separate scales", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  d <- data.frame(y = c(.12,.2,-.1,.4,.45,.01,.05,.22), id = rep(1:4, each=2),
                  row = 1:8, visit = rep(1:2,4))
  pair <- list(group = ~1|id, observation = ~1|row)
  half <- prior("normal", list(0, .2), list(0, Inf))
  fixed <- prior("point", list(.2))
  ar <- random_covariance(cor = prior("normal", list(0,.5)), cor_scale = "fisher_z")
  run <- function(...) {
    f <- bselmodel.mv(yi=y, V=diag(.04,8), data=d, measure="SMD", ...,
                      chains=1L, sample=60L, adapt=500L, burnin=20L, seed=822L,
                      silent=TRUE, parallel=FALSE, convergence_checks=NULL)
    assignment <- attr(selection_sampler_info(fit=f), "assignments")
    expect_true(method %in% names(assignment))
    expect_gte(length(assignment[[method]]), 3L)
    if (!is.null(f$analysis$mv$structure)) {
      expect_true("correlationPrimitive" %in% assignment[[method]])
    }
  }
  for (policy in c("slice", "slice.coarse")) {
    RoBMA.options(selection.sampler=policy, sampler.blocks=TRUE, sampler.joint="off")
    method <- if (policy=="slice") "RoBMA::FactorSlice" else "RoBMA::CorrectedBlock"
    run(random=pair, prior_heterogeneity=fixed)
    run(random=pair, scale=list(group=~1, observation=~1),
        prior_scale=list(group=list(intercept=half), observation=list(intercept=half)))
    run(random=~ar1(visit|id), prior_heterogeneity=prior_random(sd=fixed, covariance=ar))
  }
})

test_that("session counts include each worker's corrections once", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  RoBMA.options(selection.sampler="slice.coarse", sampler.joint="off", max_cores=2L)
  selection_sampler_info(clear=TRUE)
  on.exit(selection_sampler_info(clear=TRUE), add=TRUE)
  f <- bselmodel.mv(yi=y, V=matrix(c(.04,.01,.01,.04),2), random=~1|id,
    data=data.frame(y=c(.52,-.04), id=1:2), measure="SMD",
    prior_effect=prior("normal",list(0,.35)), prior_heterogeneity=prior("point",list(.12)),
    prior_bias=prior_weightfunction("one-sided",.025,wf_fixed(c(1,.15))),
    effect_direction="positive", chains=2L, sample=50L, adapt=100L, burnin=10L,
    seed=421L, silent=TRUE, parallel=TRUE, cores=2L, convergence_checks=NULL)
  details <- attr(selection_sampler_info(fit=f), "details")
  counts <- selection_sampler_info()
  expect_equal(length(f$analysis$fit$execution$reports[[1L]]$workers), 2L)
  expect_gt(counts$proposed, 0)
  expect_equal(counts$proposed, sum(details$warm + details$proposed))
  expect_equal(counts$accepted, sum(details$warm_accepted + details$accepted))
})
