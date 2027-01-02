# Effects of factor levels and coefficients of the design columns, which 'coefficient_coding'
# selects, and the SDs and correlations of random effects of factors.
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
  levels <- paste0("rho(intercept,group[dif: ",letters[1:3],"])")
  total <- "rho_total(intercept,group)"
  samples <- as_draws_matrix(fit)
  z <- matrix(as.numeric(samples),nrow(samples),dimnames=list(NULL,colnames(samples)))
  expect_true(all(c(levels,total) %in% colnames(z)))
  expect_false(any(grepl("group[.]1|cpc",colnames(z))))
  expect_lt(max(abs(rowSums(z[,levels]))),1e-10)
  expect_equal(z[,total]^2,2*rowSums(z[,levels]^2)/3,tolerance=1e-10)
  expect_false(any(grepl("^tau2|common",colnames(z))))
  expect_equal(as.numeric(as_draws_matrix(fit,include_auxiliary=TRUE)[,"tau2_prop(group)"]), 1-a$draws[,"share1"], tolerance=1e-10)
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

test_that("an orthogonal rotation of the columns of a unit preserves the fitted covariance", {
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
})

test_that("all sources of SDs give a centered factor one SD", {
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

test_that("interactions have one SD for each level of a factor without centered contrasts", {
  plan_of <- function(random) brma.mv(yi=y,V=diag(.04,12),random=random,data=.unit_data(),measure="SMD",
    set_contrast_factor_predictors=c(group="meandif",pair="independent"),only_priors=TRUE,silent=TRUE)$analysis$mv$structure
  plan <- plan_of(~diag(0+group:pair|study))
  expect_equal(plan$sd_labels,c("group:pair[left]","group:pair[right]"))
  expect_equal(plan$sd_index,c(1L,1L,2L,2L))
  expect_equal(plan$units[[1]]$cells,paste0("group[dif: ",letters[1:3],"]:pair[left]"))
  plan <- plan_of(~us(0+group:pair|study))
  # the correlations of the two SDs are free, and those of the columns with one SD are zero
  expect_identical(grep("^cpc",names(plan$laws),value=TRUE),c("cpc3x1","cpc3x2","cpc4x1","cpc4x2"))
  expect_false(any(plan$pairs[,1]!=plan$pairs[,2] & plan$sd_index[plan$pairs[,1]]==plan$sd_index[plan$pairs[,2]]))
})

test_that("a binary factor has signed cell correlations and one absolute value", {
  d <- .unit_data()
  fit <- brma.mv(yi=y,V=diag(.04,12),mods=~pair,random=~us(1+pair|study),
                 data=d,measure="SMD",set_contrast_factor_predictors="meandif",
                 chains=1L,sample=150L,burnin=100L,adapt=500L,seed=23L,
                 convergence_checks=NULL,parallel=FALSE,silent=TRUE)
  z <- as_draws_matrix(fit)
  left <- as.numeric(z[,"rho(intercept,pair[dif: left])"])
  right <- as.numeric(z[,"rho(intercept,pair[dif: right])"])
  total <- as.numeric(z[,"rho_total(intercept,pair)"])
  expect_equal(left,-right,tolerance=1e-10)
  expect_equal(abs(right),total,tolerance=1e-10)
  test <- hypothesis(fit,"`rho_total(intercept,pair)` > .25",component="random",
                     density_method="KDE",include_probabilities=TRUE)
  expect_equal(test$prior_prob_alt,.75,tolerance=1e-8)
  expect_equal(test$posterior_prob_alt,mean(total>.25))
})

.coding_data <- function() {
  set.seed(5)
  d <- data.frame(study=rep(1:12,each=4L), f=factor(rep(letters[1:3],16L)), x=stats::rnorm(48L,2), se=.2)
  d$y <- .2*(d$f=="b") + .1*d$x + stats::rnorm(48L,0,.25)
  d
}

.coding_fit <- function(mods=NULL, random=NULL, ..., model=if (is.null(random)) brma else brma.mv) {
  error <- if (is.null(random)) list(sei=quote(se)) else list(V=quote(se^2))
  suppressWarnings(do.call(model, c(list(yi=quote(y)), error, list(data=.coding_data(), mods=mods, random=random, measure="SMD",
    chains=1L, sample=300L, burnin=200L, adapt=500L, seed=7L, silent=TRUE, convergence_checks=NULL)[if (is.null(random)) -3L else TRUE], list(...))))
}

.coding_draws <- function(...) unclass(as_draws_matrix(...))

test_that("'coefficient_coding' reports the effects of levels or the coefficients of the design", {
  centered <- paste0("f[dif: ",letters[1:3],"]")
  for (contrast in c("meandif","orthonormal")) {
    fit <- .coding_fit(~f*x, scale=~f, set_contrast_factor_predictors=contrast)
    codes <- getExportedValue("BayesTools",paste0("contr.",contrast))(3)
    effects <- .coding_draws(fit)
    raw <- .coding_draws(fit,coefficient_coding="raw")
    names <- function(x) grep("^(mu|log_tau)_",colnames(x),value=TRUE)
    expect_setequal(names(effects), c("mu_intercept",paste0("mu_",centered),"mu_x",paste0("mu_",centered,":x"),
                                      "log_tau_intercept",paste0("log_tau_",centered)))
    expect_setequal(names(raw), c("mu_intercept","mu_f{1}","mu_f{2}","mu_x","mu_f{1}:x","mu_f{2}:x",
                                  "log_tau_intercept","log_tau_f{1}","log_tau_f{2}"))
    for (prefix in c("mu_","log_tau_")) {
      expect_equal(effects[,paste0(prefix,centered)], raw[,paste0(prefix,c("f{1}","f{2}"))] %*% t(codes), ignore_attr=TRUE)
    }
    expect_equal(effects[,paste0("mu_",centered,":x")], raw[,c("mu_f{1}:x","mu_f{2}:x")] %*% t(codes), ignore_attr=TRUE)
    for (coding in c("effects","raw")) {
      draws <- .coding_draws(fit,coefficient_coding=coding)
      table <- as.data.frame(summary(fit,coefficient_coding=coding))
      for (part in list(c("location","mu_"),c("scale","log_tau_"))) {
        own <- table[table$component==part[1L] & table$parameter!="exp(intercept)",]
        expect_equal(own$Mean, unname(colMeans(draws)[paste0(part[2L],own$parameter)]))
      }
      shown <- table$parameter[table$component=="location"]
      expect_true(all(shown %in% sub("^[(]mu[)] ","",base::names(coef(fit,coefficient_coding=coding)))))
    }
    fitted <- .coding_draws(fit,coefficient_coding="raw",standardized_coefficients=TRUE)
    a <- .analysis(fit)
    expect_equal(unname(fitted[,c("mu_intercept","mu_f{1}","mu_f{2}")]), unname(a$draws[,c("mu_intercept","mu_f[1]","mu_f[2]")]))
  }
  treatment <- .coding_fit(~f*x, set_contrast_factor_predictors="treatment")
  expect_identical(.coding_draws(treatment), .coding_draws(treatment,coefficient_coding="raw"))
  expect_true(all(c("mu_f[b]","mu_f[c]","mu_f[b]:x") %in% colnames(.coding_draws(treatment))))
  for (method in list(summary,coef,as_draws,dfbetas)) {
    expect_error(method(treatment,coefficient_coding="levels"), "coefficient_coding", class="RoBMA_input_error")
  }
})

test_that("random effects of centered factors have the SD of a level and its correlations", {
  half <- prior("normal",list(0,.5),list(0,Inf))
  # the contrast columns have a uniform distribution in the unit disc as their correlations with the intercept
  set.seed(1)
  point <- matrix(stats::runif(2e6,-1,1),ncol=2L)
  point <- point[rowSums(point^2)<1,]
  odds <- function(x) mean(x)/(1-mean(x))
  levels <- paste0("rho(intercept,f[dif: ",letters[1:3],"])")
  for (contrast in c("meandif","orthonormal")) {
    fit <- .coding_fit(~f, ~us(1+f|study), prior_heterogeneity=prior_random(sd=half), set_contrast_factor_predictors=contrast)
    a <- .analysis(fit)
    plan <- a$mv$structure
    codes <- rbind(c(1,0,0),cbind(0,getExportedValue("BayesTools",paste0("contr.",contrast))(3)))
    law <- BayesTools::bt_covariance_at(plan,a$draws)
    G <- lapply(seq_len(nrow(a$draws)), function(i) Reduce("+",Map(`*`,as.numeric(law$weights[i,]),plan$kernels)))
    draws <- .coding_draws(fit)
    raw <- .coding_draws(fit,coefficient_coding="raw")
    expect_identical(grep("^(tau|rho)",colnames(draws),value=TRUE), c("tau(intercept)","tau(f)",levels,"rho_total(intercept,f)"))
    expect_identical(grep("^(tau|rho)",colnames(raw),value=TRUE), c("tau(intercept)","tau(f{1})","tau(f{2})","rho(intercept,f{1})","rho(intercept,f{2})"))
    size <- if (contrast=="meandif") 1 else sqrt(2/3)
    expect_equal(draws[,"tau(f)"], raw[,"tau(f{1})"]*size)
    expect_equal(raw[,"tau(f{1})"], raw[,"tau(f{2})"])
    for (level in 1:3) {
      weights <- codes[level+1L,-1L]
      expect_equal(draws[,levels[level]], drop(raw[,c("rho(intercept,f{1})","rho(intercept,f{2})")] %*% weights)/sqrt(sum(weights^2)))
      # every quantity is tested under its own prior
      prior <- drop(point %*% weights)/sqrt(sum(weights^2))
      for (at in c(-.3,.4)) expect_equal(hypothesis(fit,sprintf("%s > %s",levels[level],at))$BF, odds(draws[,levels[level]]>at)/odds(prior>at), tolerance=.01)
    }
    expect_equal(draws[,"rho_total(intercept,f)"], sqrt(rowSums(raw[,c("rho(intercept,f{1})","rho(intercept,f{2})")]^2)))
    expect_equal(hypothesis(fit,"rho_total(intercept,f) > 0.7")$BF,
                 odds(draws[,"rho_total(intercept,f)"]>.7)/odds(sqrt(rowSums(point^2))>.7), tolerance=.01)
    outside <- 2*stats::pnorm(-.3/(.5*size))
    expect_equal(hypothesis(fit,"tau(f) > 0.3")$BF, odds(draws[,"tau(f)"]>.3)/(outside/(1-outside)))
    expect_output(print_prior(fit,component="random"), if (contrast=="meandif") "tau(f) ~ Normal(0, 0.5)[0, Inf]" else "tau(f) ~ 0.82 * Normal(0, 0.5)[0, Inf]", fixed=TRUE)
    # names with the group, and levels without 'dif'
    test <- function(hypothesis) hypothesis(fit,hypothesis)$BF
    expect_equal(test("`tau(f | study)` > 0.3"), test("tau(f) > 0.3"))
    expect_equal(test("`tau(1 | study)` > 0.3"), test("tau(intercept) > 0.3"))
    expect_equal(test("`rho(1, f[a] | study)` > 0.4"), test(paste(levels[1L],"> 0.4")))
    expect_equal(test("rho(intercept,f[a]) > 0.4"), test(paste(levels[1L],"> 0.4")))
    expect_equal(test("`rho_total(1, f | study)` > 0.7"), test("rho_total(intercept,f) > 0.7"))
    expect_equal(prepare_plot(fit,"posterior","rho(1, f[a] | study)")$payload$curves$y, prepare_plot(fit,"posterior",levels[1L])$payload$curves$y)
  }
  # the levels themselves
  apart <- .coding_fit(~f, ~un(f|study), set_contrast_factor_predictors="meandif")
  expect_true(all(c("tau(f[a])","tau(f[b])","tau(f[c])","rho(f[a],f[b])","rho(f[a],f[c])","rho(f[b],f[c])") %in% colnames(.coding_draws(apart))))
})

test_that("shares of the variance describe the contrast columns", {
  fits <- lapply(c("meandif","orthonormal"), function(contrast) .coding_fit(~f, ~diag(1+f|study), set_contrast_factor_predictors=contrast))
  for (fit in fits) {
    raw <- .coding_draws(fit,coefficient_coding="raw",include_auxiliary=TRUE)
    expect_equal(raw[,"tau2_prop(f)"], raw[,"tau(f{1})"]^2/(raw[,"tau(intercept)"]^2+raw[,"tau(f{1})"]^2))
  }
})

test_that("the SD of a factor in original units counts the slopes of its levels", {
  fit <- .coding_fit(~f+x, ~diag(1+f+f:x|study), formula_parsing="R", set_contrast_factor_predictors="meandif")
  draws <- .coding_draws(fit)
  fitted <- .coding_draws(fit,standardized_coefficients=TRUE)
  x <- .coding_data()$x
  expect_equal(draws[,"tau(f:x)"], fitted[,"tau(f:x)"]/stats::sd(x))
  expect_equal(draws[,"tau(f)"], sqrt(fitted[,"tau(f)"]^2 + mean(x)^2*draws[,"tau(f:x)"]^2))
  expect_equal(draws[,"rho(f[dif: a],f[dif: a]:x)"], -mean(x)*draws[,"tau(f:x)"]/draws[,"tau(f)"])
  expect_equal(draws[,"rho(f[dif: a],f[dif: b]:x)"], -draws[,"rho(f[dif: a],f[dif: a]:x)"]/2)
  expect_equal(hypothesis(fit,"tau(f) > 0.1",include_probabilities=TRUE)$posterior_prob_alt, mean(draws[,"tau(f)"]>.1))
  # the size of heterogeneity is described at the mean of the predictor
  size <- summary_heterogeneity(fit)
  expect_equal(size["tau(f)","Mean"], mean(fitted[,"tau(f)"]))
  expect_output(print(size), "tau(f) corresponds to continuous predictors of the random effects at their mean.", fixed=TRUE)
})

test_that("several centered factors have correlated random effects", {
  data <- .coding_data()
  data$k <- factor(rep(c("p","q","r"),each=2L,length.out=48L))
  fit <- suppressWarnings(brma.mv(y,se^2,data=data,mods=~f+k,random=~us(1+f+k|study),measure="SMD",set_contrast_factor_predictors="orthonormal",
                                  prior_heterogeneity=prior_random(sd=prior("normal",list(0,.5),list(0,Inf))),
                                  chains=1L,sample=300L,burnin=200L,adapt=500L,seed=7L,silent=TRUE,convergence_checks=NULL))
  plan <- .analysis(fit)$mv$structure
  law <- BayesTools::bt_covariance_at(plan,.analysis(fit)$draws)
  codes <- rbind(c(1,0,0,0,0),cbind(0,BayesTools::contr.orthonormal(3),0,0),cbind(0,0,0,BayesTools::contr.orthonormal(3)))
  cells <- lapply(seq_len(nrow(law$weights)), function(i) {
    G <- matrix(0,5L,5L)
    G[rbind(plan$pairs,plan$pairs[,2:1])] <- law$weights[i,]
    stats::cov2cor(codes %*% G %*% t(codes))
  })
  draws <- .coding_draws(fit)
  names <- c("intercept",paste0("f[dif: ",letters[1:3],"]"),paste0("k[dif: ",c("p","q","r"),"]"))
  for (i in 1:4) for (j in 5:7) expect_equal(draws[,sprintf("rho(%s,%s)",names[i],names[j])], vapply(cells,function(R) R[i,j],0), ignore_attr=TRUE)
  # the LKJ density of five columns gives each correlation the law 2 Beta(2.5, 2.5) - 1
  odds <- function(p) p/(1-p)
  name <- "rho(f[dif: a],k[dif: r])"
  expect_equal(hypothesis(fit,paste(name,"> 0.3"))$BF, odds(mean(draws[,name]>.3))/odds(stats::pbeta(.65,2.5,2.5,lower.tail=FALSE)))
  expect_output(print_prior(fit,component="random"),"fixed identity block on f [dim 2], k [dim 2]",fixed=TRUE)
})
