# Exchangeable units use a shared SD and a basis-free public covariance.
.unit_data <- function() {
  data.frame(y=seq(-.2,.5,length.out=12L),group=factor(rep(letters[1:3],4L)),
             pair=factor(rep(c("left","right"),each=3L,length.out=12L)),
             study=factor(rep(1:4,each=3L)), x=seq(-1,1,length.out=12L))
}

.unit_fit <- function(kind="auto", model=brma.mv, random=~us(1+group|study), only=FALSE) {
  law <- switch(kind,
    explicit=prior_random(sd=prior("gamma",list(2,4))),
    weighted=prior_random(allocation=random_variance_allocation("units",target="sd_component",
      sd=prior("normal",list(0,.3),list(0,Inf)),weights=c(group=3,intercept=2))),
    override=prior_random(study=random_block(contrasts=c(group="orthonormal"))),
    prior("normal",list(0,.3),list(0,Inf)))
  model(yi=y,V=diag(.04,12),mods=~group,random=random,data=.unit_data(),measure="SMD",
        prior_heterogeneity=law,set_contrast_factor_predictors=if (kind=="override") "treatment" else "meandif",
        sample=300L,burnin=100L,adapt=500L,chains=1L,seed=42L,convergence_checks=NULL,
        only_priors=only,silent=TRUE,parallel=FALSE)
}

test_that("a mixed block shares SDs and reports level and multiple correlations", {
  fit <- .unit_fit()
  a <- fit$analysis
  plan <- a$mv$structure
  expect_identical(plan$sd_labels,c("intercept","group"))
  expect_identical(plan$vine_order,c(2L,3L,1L))
  expect_identical(names(plan$laws),c("share1","cpc3x1","cpc3x2"))
  levels <- paste0("rho(intercept,group[",letters[1:3],"])")
  total <- "rho_total(intercept,group)"
  samples <- as_draws_matrix(fit)
  z <- matrix(as.numeric(samples),nrow(samples),dimnames=list(NULL,colnames(samples)))
  expect_true(all(c(levels,total) %in% colnames(z)))
  expect_false(any(grepl("group[.]1|cpc",colnames(z))))
  expect_lt(max(abs(rowSums(z[,levels]))),1e-10)
  expect_equal(z[,total]^2,2*rowSums(z[,levels]^2)/3,tolerance=1e-10)
  expect_equal(z[,"tau2_prop(group)"], 1-a$draws[,"share1"], tolerance=1e-10)
  table <- as.data.frame(summary_heterogeneity(fit))
  expect_identical(table$parameter,c("tau_common","tau2_common","tau(intercept)","tau(group)",
    "tau2(intercept)","tau2(group)",levels,total,"tau2_prop(intercept)","tau2_prop(group)"))
  expect_equal(table$Mean[table$parameter==total],mean(z[,total]))
  # Independent observation-space density with the two unit columns
  # first in the Cholesky vine, then permuted back to design order.
  d <- .unit_data()
  x <- a$draws[seq_len(5L),names(a$model$priors),drop=FALSE]
  dense <- apply(x,1L,function(row) {
    u <- 2*row[["cpc3x1"]]-1
    v <- (2*row[["cpc3x2"]]-1)*sqrt(1-u^2)
    R <- matrix(c(1,u,v,u,1,0,v,0,1),3L)
    share <- row[["share1"]]
    sd <- row[["tau"]]*sqrt(2*c(share,1-share,1-share))
    S <- (plan$Z %*% (R * tcrossprod(sd)) %*% t(plan$Z)) * outer(d$study,d$study,"==")
    V <- S + diag(.04,nrow(d))
    residual <- d$y - drop(a$design$matrix %*% row[a$design$ids])
    -.5*(length(residual)*log(2*pi) + as.numeric(determinant(V,logarithm=TRUE)$modulus) +
         sum(residual*solve(V,residual)))
  })
  expect_equal(unname(BayesTools::bt_jags_target(a$fit)(x)),unname(dense),tolerance=1e-7)
  expect_equal(unname(.joint_log_lik(a,x)),unname(dense),tolerance=1e-7)
  # A signed projection has the first LKJ marginal. The squared length
  # of the projection is Uniform(0,1) for this two-column unit and eta=1.
  region <- hypothesis(fit,paste0("`",total,"` > .5"),component="random",
                       density_method="KDE",include_probabilities=TRUE)
  expect_equal(region$prior_prob_alt,.75,tolerance=1e-8)
  expect_equal(region$posterior_prob_alt,mean(z[,total]>.5))
  signed <- hypothesis(fit,paste0("`",levels[1L],"` > .4"),component="random",
                       density_method="KDE",include_probabilities=TRUE)
  expect_equal(signed$prior_prob_alt,stats::pbeta(.7,1.5,1.5,lower.tail=FALSE),tolerance=1e-8)
  expect_equal(signed$posterior_prob_alt,mean(z[,levels[1L]]>.4))
  expect_error(hypothesis(fit,paste0("`",total,"` = 0"),component="random",density_method="KDE"),
               class="BayesTools_zero_ordinate")
})

test_that("orthogonal basis rotations preserve all reported correlations and the fitted covariance", {
  setup <- .unit_fit("override",only=TRUE)
  plan <- setup$analysis$mv$structure
  expect_equal(crossprod(plan$units[[1L]]$weights),diag(2),tolerance=1e-10)
  # Rotate both the physical design and the underlying covariance.
  r <- c(.32,-.44)
  Q <- matrix(c(.6,.8,-.8,.6),2L)
  u <- function(r) c(.5,(1+r[1L])/2,(1+r[2L]/sqrt(1-r[1L]^2))/2)
  draws <- function(r) matrix(u(r),1L,dimnames=list(NULL,names(plan$laws)))
  unit <- plan$units[[1L]]
  unit$weights <- unit$weights %*% Q
  Z <- plan$Z
  Z[,2:3] <- Z[,2:3] %*% Q
  rotated <- BayesTools::bt_covariance(Z,setup$analysis$mv$blocks[[1L]],"us",
    labels=plan$labels, units=list(unit))
  first <- BayesTools::bt_covariance_at(plan,draws(r))
  next_law <- BayesTools::bt_covariance_at(rotated,draws(drop(crossprod(Q,r))))
  combine <- function(w,p) Reduce("+",Map(function(x,k) x*k,as.numeric(w$weights),p$kernels))
  expect_equal(combine(first,plan),combine(next_law,rotated),tolerance=1e-10)
  R <- function(p,w) vapply(.exchangeable_pairs(p),function(pair) .unit_correlation(p,w$weights,diag(3),pair),0)
  expect_equal(R(plan,first),R(rotated,next_law),tolerance=1e-10)
  expect_equal(unname(R(plan,first)[4L]),sqrt(sum(r^2)),tolerance=1e-10)
})

test_that("all fitted SD sources use exchangeable units rather than basis coordinates", {
  explicit <- .unit_fit("explicit")
  a <- explicit$analysis
  expect_length(a$mv$structure$axis_ids,2L)
  samples <- as_draws_matrix(explicit)
  z <- matrix(as.numeric(samples),nrow(samples),dimnames=list(NULL,colnames(samples)))
  expect_equal(unname(z[,c("tau(intercept)","tau(group)")]),
               unname(a$draws[,a$mv$structure$axis_ids]), tolerance=1e-10)
  expect_false(any(startsWith(colnames(z),"tau2_prop")))
  weighted <- .unit_fit("weighted",only=TRUE)$analysis$mv$structure
  expect_equal(weighted$laws$share1$parameters,list(alpha=2,beta=3))
  expect_equal(weighted$variance_multiplier,1)
  diagonal <- .unit_fit(random=~diag(1+group|study),only=TRUE)$analysis$mv$structure
  expect_identical(names(diagonal$laws),"share1")
  alone <- .unit_fit(random=~us(0+group|study))
  expect_length(alone$analysis$mv$structure$laws,0L)
  expect_identical(intersect(colnames(as_draws_matrix(alone)),c("tau","tau(group)")),"tau(group)")
})

test_that("interactions have one SD for each nonexchangeable partner", {
  cfg <- random_block(contrasts=c(group="meandif",pair="independent"))
  block <- .random_syntax(~diag(0+group:pair|study))
  plan <- .random_design(block,.unit_data(),diag(12),cfg,prior_random(),FALSE,"treatment")
  expect_equal(plan$sd_labels,c("group:pair[left]","group:pair[right]"))
  expect_equal(plan$sd_index,c(1L,1L,2L,2L))
  expect_equal(plan$units[[1]]$cells,paste0("group[",letters[1:3],"]:pair[left]"))
  block$kind <- "us"
  expect_error(.random_design(block,.unit_data(),diag(12),cfg,prior_random(),FALSE,"treatment"),
               class="BayesTools_random_effects_exchangeable_units_unavailable")
})

test_that("a binary factor has signed cell correlations and one absolute value", {
  d <- .unit_data()
  fit <- brma.mv(yi=y,V=diag(.04,12),mods=~pair,random=~us(1+pair|study),
                 data=d,measure="SMD",set_contrast_factor_predictors="meandif",
                 chains=1L,sample=150L,burnin=100L,adapt=500L,seed=23L,
                 convergence_checks=NULL,parallel=FALSE,silent=TRUE)
  z <- as_draws_matrix(fit)
  left <- as.numeric(z[,"rho(intercept,pair[left])"])
  right <- as.numeric(z[,"rho(intercept,pair[right])"])
  total <- as.numeric(z[,"rho_total(intercept,pair)"])
  expect_equal(left,-right,tolerance=1e-10)
  expect_equal(abs(right),total,tolerance=1e-10)
  test <- hypothesis(fit,"`rho_total(intercept,pair)` > .25",component="random",
                     density_method="KDE",include_probabilities=TRUE)
  expect_equal(test$prior_prob_alt,.75,tolerance=1e-8)
  expect_equal(test$posterior_prob_alt,mean(total>.25))
})
