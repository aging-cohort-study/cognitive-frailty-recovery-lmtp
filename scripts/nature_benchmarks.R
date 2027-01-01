data.table::setDTthreads(1L)
# Independent baseline benchmarks. Run from the study root.
# The original aggregate tables use rounded odds ratios, limits and P values.
# Keep unrounded quantities here to allow independent display-level checks.
options(stringsAsFactors=FALSE, digits=16)
outdir <- "benchmarks"
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
output <- function(d,name) write.csv(d,file.path(outdir,paste0("benchmark_",name,".csv")),row.names=FALSE)
d <- read.csv("data_clean/ALL5_impaired_baseline_ordered_upload.csv", na.strings=c("","NA"))
stopifnot(nrow(d)==25436L, !anyDuplicated(d$person_uid))
endpoints <- c("ever_alive_improved","ever_reverted_robust")
stopifnot(identical(is.na(d[[endpoints[1]]]),is.na(d[[endpoints[2]]])))
d <- d[!is.na(d[[endpoints[1]]]),]
stopifnot(nrow(d)==21388L, sum(d[[endpoints[1]]])==5988L, sum(d[[endpoints[2]]])==5231L)
d$dual_regime_t1 <- factor(d$dual_regime_t1,levels=c("0_Neither","1_Social_only","2_Digital_only","3_Both_engaged"))
d$ordinal <- as.integer(d$dual_regime_t1)-1L
s1 <- c("age","sex","cohort","baseline_state")
s2 <- c(s1,"edu","marital","income_q","emp")
s3 <- c(s2,"smoke","drink","pa","bmi_cat","ncd","lonely","pre_state","soc_t0","dig_t0")
for(v in setdiff(s3,"age")) d[[v]] <- as.factor(d[[v]])
models <- list(s1,s2,s3)
fit <- function(y,x,z) stats::glm(stats::reformulate(x,response=y),data=z,family=stats::binomial(),na.action=stats::na.fail)
summary_row <- function(g,k) {
  s <- summary(g)$coefficients[k,,drop=FALSE]
  ci <- stats::qnorm(.975)*s[,2]
  data.frame(term=rownames(s), log_or=s[,1], se=s[,2], odds_ratio=exp(s[,1]),
             lower=exp(s[,1]-ci),upper=exp(s[,1]+ci),p_value=s[,4],row.names=NULL)
}
logit <- calibration <- NULL
for(y in endpoints) {
  for(j in seq_along(models)) {
    g <- fit(y,c("dual_regime_t1",models[[j]]),d)
    tfit <- fit(y,c("ordinal",models[[j]]),d)
    stopifnot(g$converged,tfit$converged)
    rows <- rbind(summary_row(g,grep("^dual_regime_t1",names(coef(g)))),summary_row(tfit,"ordinal"))
    logit <- rbind(logit,data.frame(endpoint=y,model=j,rows))
  }
  # Apparent calibration in the same participants used to fit model 3.
  pr <- fitted(g)
  lp <- predict(g,type="link")
  a <- d[[y]]
  n1 <- sum(a)
  auc <- (sum(rank(pr)[a==1])-n1*(n1+1)/2)/(n1*(length(a)-n1))
  intercept <- coef(stats::glm(a~offset(lp),family=stats::binomial()))[1]
  slope <- coef(stats::glm(a~lp,family=stats::binomial()))[2]
  calibration <- rbind(calibration,data.frame(endpoint=y,n=length(a),events=n1,auc=auc,
          brier=mean((pr-a)^2),intercept=unname(intercept),slope=unname(slope)))
}
output(logit,"logistic")
output(calibration,"calibration")
channels <- c("soc_t1","dig_t1")
site <- do.call(rbind,lapply(split(d,d$cohort),function(z) {
  f <- fit(endpoints[1],c(channels,setdiff(s3,"cohort")),droplevels(z))
  stopifnot(f$converged)
  data.frame(cohort=as.character(z$cohort[1]),n=nrow(z),events=sum(z[[endpoints[1]]]),summary_row(f,channels))
}))
meta <- do.call(rbind,lapply(channels,function(x) {
  dat <- site[site$term==x,]
  m <- metafor::rma.uni(yi=log_or,sei=se,data=dat,method="REML",test="adhoc")
  dat$weight <- as.numeric(weights(m))
  pooled <- data.frame(cohort="REML", n=sum(dat$n), events=sum(dat$events), term=x,log_or=as.numeric(m$b),se=m$se,
              odds_ratio=exp(m$b[1]),lower=exp(m$ci.lb),upper=exp(m$ci.ub),p_value=m$pval,weight=100)
  pred <- exp(pooled$log_or+c(-1,1)*qt(.975,m$k-2)*sqrt(m$tau2+m$se^2))
  z <- rbind(dat,pooled)
  z$tau2 <- z$Q <- z$Q_p <- z$I2 <- z$pred_lower <- z$pred_upper <- NA_real_
  z[nrow(z),c("tau2","Q","Q_p","I2","pred_lower","pred_upper")] <- c(m$tau2,m$QE,m$QEp,m$I2,pred)
  z
}))
output(meta,"meta")
print(logit[logit$model==3,])
print(calibration)
print(meta[meta$cohort=="REML",])
