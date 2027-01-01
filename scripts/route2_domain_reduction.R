data.table::setDTthreads(1L)
# Order-invariant recovery analyses. Run at the project root after fitting the
# first-stage imputations, propensity models and ascertainment models.
source("scripts/stage1_estimates.R")
seeds <- 0x0135296AL + 0:9
output <- "results_route2"
work <- file.path(output,"work")
write_table <- function(x,name)
  data.table::fwrite(x,file.path(output,paste0("route2_",name,".csv")),nThread=1L,na="")
ndom <- function(s) ifelse(s==0,0L,ifelse(s %in% 1:2,1L,2L))
define_y <- function(d) {
  a <- d$state_start
  b <- d$state_next
  stopifnot(all(a %in% 1:3),all(is.na(b) | b %in% 0:4))
  d$alive_domain_reduced <- ifelse(is.na(b),NA_real_,as.numeric(b %in% 0:2 & ndom(b)<ndom(a)))
  d$survivor_domain_reduced <- ifelse(is.na(b) | b==4L,NA_real_,d$alive_domain_reduced)
  d$survivor_robust <- ifelse(is.na(b) | b==4L,NA_real_,d$alive_robust)
  d$cf_partial <- ifelse(a==3 & !is.na(b),as.numeric(b %in% 1:2),NA_real_)
  d$cf_to_pf_only <- ifelse(a==3 & !is.na(b),as.numeric(b==1),NA_real_)
  d$cf_to_ci_only <- ifelse(a==3 & !is.na(b),as.numeric(b==2),NA_real_)
  stopifnot(all(is.na(b)==(d$cens==0)),all(is.na(d$survivor_robust)==(d$cens_surv==0)),
            all(d$alive_improved-d$alive_domain_reduced==(a==2 & b==1),na.rm=TRUE),
            all(d$alive_domain_reduced[a!=3]==d$alive_robust[a!=3],na.rm=TRUE),
            all(d$cf_partial+d$alive_robust==d$alive_domain_reduced,na.rm=TRUE))
  d
}
init_worker <- function() {
  options(ranger.num.threads=1L)
  data.table::setDTthreads(1L)
  suppressPackageStartupMessages({library(lmtp);library(SuperLearner);library(gam)})
  invisible(lapply(c("ranger","nnls","withr"),loadNamespace))
  stopifnot(as.character(packageVersion("lmtp"))=="1.5.4")
  NULL
}
get_bank <- function(job,d) {
  setNames(lapply(s1_arms,function(a) {
    job$arm <- a
    z <- readRDS(stage_path(job))
    check_data(z,d,job$imputation)
    stopifnot(z$job$arm==a,z$job$site==job$site,z$job$mode==job$mode,z$job$imputation==job$imputation)
    z
  }),s1_arms)
}
# For one time point the lmtp outcome step fits on observed training rows
# and applies the training-sample fluctuation to held-out predictions.
# The factual and shifted evaluations use the same initial regression. For
# treatments with a matched natural arm each arm has its own fluctuation.
fit_policy <- function(d,job,bank,ep,subset_cf=FALSE) {
  j <- job$imputation
  seed <- 0x0135296AL + j - 1L
  use <- if(subset_cf) which(d$state_start==3L) else seq_len(nrow(d))
  x <- adjustment(d,job$mode!="SA4")
  w <- lapply(bank,function(z) z$pred[[1L]]$w[use])
  y <- d[[ep]][use]
  id <- d$person_id[use]
  fold <- bank[[1]]$fold[use]
  stopifnot(all(vapply(w,function(z)all(is.finite(z)) && all(z[is.na(y)]==0),logical(1))))
  ans <- lapply(w,function(z) list(q=rep(NA_real_,length(y)),qd=rep(NA_real_,length(y)),w=z))
  checks <- list()
  for(arm in head(s1_arms,3L)) {
    a <- switch(arm,soc_ipsi="soc",dig_ipsi="dig",dual_step="dual_score")
    other <- switch(a,soc="dig",dig="soc",dual_score=NULL)
    xx <- x
    if(length(other)) xx[[other]] <- d[[other]]
    stopifnot(identical(bank[[arm]]$vars,names(xx)))
    xx[[a]] <- d[[a]]
    draw <- seed + 1000L*match(job$cohort,cohorts) + 50L*match(arm,s1_arms)
    shifted <- if(arm=="dual_step") pmin(d[[a]]+1,2) else withr::with_seed(draw,lmtp::ipsi(2)(d,a))
    xx <- xx[use,,drop=FALSE]
    if(subset_cf) xx <- xx[vapply(xx,function(z) length(unique(z))>1L,logical(1))]
    stopifnot(a %in% names(xx))
    xx$..i..lmtp_id <- id
    xx$y <- y
    ref <- switch(arm,soc_ipsi="natural",dual_step="dual_natural",dig_ipsi=NULL)
    set.seed(seed)
    for(h in 1:5) {
      train <- which(fold!=h & !is.na(y))
      test <- which(fold==h)
      stopifnot(!length(intersect(id[train],id[test])),length(test)>0L,length(unique(y[train]))==2L)
      fit <- lmtp:::run_ensemble(xx[train,,drop=FALSE],"y",lib_out,"binomial","..i..lmtp_id",2L)
      cf <- unname(fit$coef)
      stopifnot(length(cf)==4L,all(is.finite(cf)),abs(sum(cf)-1)<1e-6)
      vx <- xx[test,,drop=FALSE]
      vx[[a]] <- shifted[use[test]]
      pr <- predict(fit,rbind(xx[train,,drop=FALSE],xx[test,,drop=FALSE],vx),1e-5)
      obs <- pr[seq_along(train)]
      q <- pr[length(train)+seq_along(test)]
      qd <- pr[length(train)+length(test)+seq_along(test)]
      stopifnot(all(is.finite(pr)))
      for(k in c(arm,ref)) {
        fluc <- lmtp:::fluc(y[train],obs,w[[k]][train])
        stopifnot(fluc$converged,is.finite(coef(fluc)))
        ans[[k]]$q[test] <- lmtp:::update(fluc,q)
        ans[[k]]$qd[test] <- lmtp:::update(fluc,if(k==arm) qd else q)
      }
      checks[[length(checks)+1L]] <- data.frame(endpoint=ep,arm,fold=h,train=length(train),test=length(test),
            mean=cf[1],glm=cf[2],forest=cf[3],gam=cf[4],errors=sum(fit$errorsInLibrary)+sum(fit$errorsInCVLibrary))
    }
  }
  list(p=ans,diag=do.call(rbind,checks))
}
fit_joint_y <- function(d,job) {
  j <- job$imputation
  z <- readRDS(joint_path(job$cohort,j))
  check_data(list(fold=z$fold,id=z$person_uid,wave=z$episode_k),d,j)
  xx <- data.frame(adjustment(d),soc=d$soc,dig=d$dig,both=d$soc*d$dig)
  m <- matrix(NA_real_,nrow(d),4L)
  set.seed(0x0135296AL + j - 1L)
  checks <- list()
  for(h in 1:5) {
    t <- z$fold!=h & d$cens==1
    v <- z$fold==h
    qx <- do.call(rbind,lapply(0:3,function(k){
      q <- xx[v,]; q$soc <- k%%2; q$dig <- k%/%2; q$both <- q$soc*q$dig; q
    }))
    fit <- SuperLearner::SuperLearner(Y=d$alive_domain_reduced[t],X=xx[t,,drop=FALSE],newX=qx,
             family=binomial(),id=d$person_id[t],SL.library=lib_out,cvControl=list(V=2L),
             env=environment(SuperLearner::SuperLearner))
    cf <- unname(fit$coef)
    stopifnot(length(cf)==4L,all(is.finite(cf)),abs(sum(cf)-1)<1e-6)
    m[v,] <- matrix(pmax(0,pmin(1,as.numeric(fit$SL.predict))),ncol=4L)
    checks[[h]] <- data.frame(endpoint="alive_domain_reduced",arm="joint",fold=h,train=sum(t),test=sum(v),
         mean=cf[1],glm=cf[2],forest=cf[3],gam=cf[4],errors=sum(fit$errorsInLibrary)+sum(fit$errorsInCVLibrary))
  }
  stopifnot(all(is.finite(m)))
  list(m=m,diag=do.call(rbind,checks))
}
job_path <- function(job) file.path(work,paste0(paste(job$site,job$mode,job$imputation,job$ep,sep="_"),".rds"))
fit_job <- function(job,resume=FALSE) {
  path <- job_path(job)
  if(resume && file.exists(path)) return("")
  tryCatch({
    d <- define_y(load_imp(job$cohort,job$imputation))
    if(job$mode=="country") d <- d[d$country==job$site,]
    rownames(d) <- NULL
    warn <- character()
    z <- withCallingHandlers({
      if(job$ep=="joint") fit_joint_y(d,job) else
        fit_policy(d,job,get_bank(job,d),job$ep,startsWith(job$ep,"cf_"))
    },warning=function(w){warn <<- c(warn,conditionMessage(w));invokeRestart("muffleWarning")})
    z$warnings <- table(warn)
    z$job <- job
    saveRDS(z,path,compress=FALSE)
    message(Sys.time()," Done ",basename(path))
    ""
  },error=function(e) {
    msg <- paste(basename(path),conditionMessage(e))
    message("ERROR ",msg)
    msg
  })
}
make_jobs <- function() {
  x <- do.call(rbind,Filter(function(j)j$arm=="natural",stage_jobs()))
  x$ep <- ifelse(x$mode=="SA3","survivor_domain_reduced","alive_domain_reduced")
  p <- x[x$mode=="primary",]
  z <- rbind(p,transform(p,ep="cf_partial"),transform(p,ep="joint"),
             x[x$mode!="primary",],transform(x[x$mode=="SA3",],ep="survivor_robust"),
             transform(x[x$mode=="SA4",],ep="alive_robust"),
             transform(p,ep="cf_to_pf_only"),transform(p,ep="cf_to_ci_only"))
  split(z,seq_len(nrow(z)))
}
run_jobs <- function(resume=FALSE) {
  dir.create(work,recursive=TRUE,showWarnings=FALSE)
  jobs <- make_jobs()
  workers <- max(1L,min(8L,as.integer(Sys.getenv("STAGE1_WORKERS",parallel::detectCores()-2L))))
  cl <- parallel::makeCluster(workers,outfile=file.path(work,"fit.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/route2_domain_reduction.R"); init_worker()})
  ans <- parallel::parLapplyLB(cl,jobs,fit_job,resume=resume,chunk.size=1L)
  err <- unlist(ans)
  if(any(nzchar(err))) stop(paste(err[nzchar(err)],collapse="\n"))
}

# Reconcile independently counted people, episodes and known destinations.
denominators <- function() {
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  base <- read_stage("data_clean/ALL5_baseline_observed.csv")
  stopifnot(!anyDuplicated(base$person_uid))
  audit <- trans <- list()
  for(co in cohorts) {
    d <- define_y(read_stage(imp_file(co)))
    bl <- base[base$cohort==co,]
    ids <- unique(d$person_uid)
    elig <- bl$person_uid %in% ids
    impaired <- bl$state_start>0
    follow <- !is.na(bl$ever_alive_improved)
    stopifnot(all(elig[impaired]),setequal(d$person_uid[d$episode_k==1L],bl$person_uid[impaired]),
              all(follow==!is.na(bl$ever_reverted_robust)))
    audit[[co]] <- data.frame(cohort=co,baseline=nrow(bl),baseline_impaired=sum(impaired),
           benchmark=sum(impaired & follow),without_follow_up=sum(impaired & !follow),
           contributors=length(ids),baseline_eligible=sum(elig),initially_robust=sum(elig & !impaired),
           delayed=sum(!ids %in% bl$person_uid),intervals=nrow(d),known=sum(d$cens),
           unknown=sum(!d$cens),deaths=sum(d$state_next==4,na.rm=TRUE),robust=sum(d$alive_robust,na.rm=TRUE),
           reduced=sum(d$alive_domain_reduced,na.rm=TRUE),ordered=sum(d$alive_improved,na.rm=TRUE))
    mat <- table(factor(d$state_start,levels=1:3),factor(ifelse(is.na(d$state_next),5,d$state_next),levels=0:5))
    colnames(mat) <- c(paste0("to_",0:4),"unknown")
    trans[[co]] <- data.frame(cohort=co,state_start=1:3,unclass(mat),known=rowSums(mat[,1:5]),n=rowSums(mat))
  }
  au <- do.call(rbind,audit)
  au <- rbind(au,data.frame(cohort="All",as.list(colSums(au[,-1]))))
  stopifnot(all(au$baseline_impaired+au$initially_robust==au$baseline_eligible),
            all(au$contributors==au$baseline_eligible+au$delayed),
            all(au$known+au$unknown==au$intervals),
            all(as.numeric(au[au$cohort=="All",-1])==
              c(102032,25436,21388,4048,40427,33913,8477,6514,56617,41306,15311,7090,8197,9116,9504)))
  tr <- do.call(rbind,trans)
  agg <- aggregate(tr[,-(1:2)],list(state_start=tr$state_start),sum)
  stopifnot(all(agg$n==c(45627,6037,4953)),all(agg$to_0==c(6347,1633,217)),
            agg$to_1[2]==388,agg$to_2[1]==350,agg$known[3]==3132,agg$to_1[3]==802,agg$to_2[3]==117)
  tr <- rbind(tr,data.frame(cohort="All",agg))
  write_table(au,"denominator_audit")
  write_table(tr,"episode_transitions")
}
read_fit <- function(job) {
  z <- readRDS(job_path(job))
  stopifnot(identical(z$job,job))
  z
}
# Conditional TMLE uses a fresh fluctuation on the held-out predictions
# restricted to the group. For full samples the fold-specific update stands.
policy_rows <- function(job,d,p) {
  j <- job$imputation
  ep <- job$ep
  mode <- job$mode
  if(startsWith(ep,"cf_")) {
    d <- d[d$state_start==3L,]
    sets <- list(state3=seq_len(nrow(d)))
  } else if(mode=="primary") {
    sets <- groups(d,mode,"alive_improved")
    if(ep=="alive_robust") sets <- sets[intersect(names(sets),c("SA1","SA3","SA5"))]
  } else sets <- setNames(list(seq_len(nrow(d))),mode)
  rows <- list()
  for(analysis in names(sets)) {
    sel <- sets[[analysis]]
    endpoint <- if(analysis=="SA3") sub("^alive_","survivor_",ep) else ep
    s <- d[sel,]
    y <- s[[endpoint]]
    stopifnot(length(y)==nrow(s),identical(as.numeric(y),as.numeric(d[[ep]][sel])))
    info <- context(s,job$site,j,endpoint,analysis)
    scores <- lapply(p,function(z)
      target(y,z$q[sel],z$qd[sel],z$w[sel],update=length(sel)!=nrow(d) || startsWith(ep,"cf_")))
    for(a in head(s1_arms,3L)) {
      ref <- if(a=="dual_step") "dual_natural" else "natural"
      rows[[length(rows)+1L]] <- pair_rows(info,a,scores[[a]],scores[[ref]],s$person_id)
    }
  }
  est <- do.call(rbind,rows)
  if(job$cohort!="SHARE" && "primary" %in% names(sets)) {
    country <- est[est$analysis=="primary",]
    country$analysis <- "country"
    country$site <- unique(d$country)
    est <- rbind(est,country)
  }
  est
}
joint_rows <- function(job,d,m) {
  co <- job$cohort; j <- job$imputation
  z <- readRDS(joint_path(co,j))
  check_data(list(fold=z$fold,id=z$person_uid,wave=z$episode_k),d,j)
  ep <- "alive_domain_reduced"
  y <- d[[ep]]
  info <- context(d,co,j,ep,"primary")
  g <- z$joint
  stopifnot(max(abs(rowSums(g)-1))<1e-10,all(is.finite(z$obs)))
  pobs <- pmax(.01,z$obs)
  id <- d$person_id
  r <- d$dual_regime+1
  ii <- seq_len(nrow(d))
  observed_m <- m[cbind(ii,r)]
  estimates <- list()
  # Cross-fitted one-step odds estimates include the propensity derivative.
  for(a in c("soc","dig")) {
    i0 <- if(a=="soc") 1+2*d$dig else 1+d$soc
    i1 <- i0+if(a=="soc") 1 else 2
    g0 <- g[cbind(ii,i0)]; g1 <- g[cbind(ii,i1)]
    stopifnot(all(g0+g1>0))
    prob <- g1/(g0+g1)
    res <- lapply(c(1,odds_grid),function(delta)
      delta_score(y,d[[a]],prob,pobs,m[cbind(ii,i0)],m[cbind(ii,i1)],delta))
    for(k in seq_along(odds_grid)) {
      name <- paste0(a,"_odds",round(odds_grid[k]*100))
      estimates[[name]] <- pair_rows(info,name,res[[k+1]]$fit,res[[1]]$fit,id)
    }
  }
  # Order 00, 10, 01, 11. The baseline intervention 00 is also stored as
  # theta_ref alongside each comparison, and as mu00 in the covariance table.
  fits <- lapply(1:4,function(k) {
    w <- d$cens*(r==k)/pobs/pmax(g[,k],.001)
    target(y,observed_m,m[,k],w)
  })
  for(k in 2:4) estimates[[regime_names[k]]] <-
    pair_rows(info,paste0("joint",regime_names[k]),fits[[k]],fits[[1]],id)
  interaction <- joint_interaction(fits,info,id)
  estimates$interaction <- interaction$est
  list(est=do.call(rbind,estimates),covariance=interaction$covariance)
}
collect_job <- function(job) {
  d <- define_y(load_imp(job$cohort,job$imputation))
  if(job$mode=="country") d <- d[d$country==job$site,]
  rownames(d) <- NULL
  z <- read_fit(job)
  if(job$ep=="joint") return(joint_rows(job,d,z$m))
  est <- policy_rows(job,d,z$p)
  if(job$mode=="primary" && job$ep=="alive_domain_reduced") {
    # Reuse the held-out robust predictions for two additional subsets and
    # the ELSA survivor analysis (no linked deaths).
    job$ep <- "alive_robust"
    p <- lapply(get_bank(job,d),function(x) x$pred$alive_robust)
    est <- rbind(est,policy_rows(job,d,p))
  }
  list(est=est)
}


# Compare keys and unrounded values for the original endpoints before
# publishing the integrated tables. All pairing is within person and draw.
confirm_original <- function(new,stem,key) {
  old <- read_stage(file.path("results",paste0("stage1_",stem,".csv")))
  make_id <- function(x) do.call(paste,c(x[key],sep="|"))
  idx <- match(make_id(old),make_id(new))
  stopifnot(!anyNA(idx),!anyDuplicated(idx))
  for(nm in c("estimate","se","lower","upper","p_value","i2"))
    stopifnot(max(abs(new[[nm]][idx]-old[[nm]]))<1e-8)
  invisible(TRUE)
}
collect_all <- function() {
  jobs <- make_jobs()
  stopifnot(all(vapply(jobs,function(j)file.exists(job_path(j)),logical(1))))
  workers <- max(1L,min(8L,as.integer(Sys.getenv("STAGE1_WORKERS",parallel::detectCores()-2L))))
  cl <- parallel::makeCluster(workers,outfile=file.path(work,"collection.log"))
  on.exit(parallel::stopCluster(cl),add=TRUE)
  parallel::clusterEvalQ(cl,{source("scripts/route2_domain_reduction.R");data.table::setDTthreads(1L);NULL})
  ans <- parallel::parLapplyLB(cl,jobs,collect_job,chunk.size=1L)
  combine <- function(name,stem) {
    old <- read_stage(file.path("results",paste0("stage1_",stem,".csv")))
    as.data.frame(data.table::rbindlist(c(list(old),lapply(ans,"[[",name)),use.names=TRUE))
  }
  estimates <- combine("est","lmtp_imputations")
  covs <- combine("covariance","joint_covariance")
  stopifnot(nrow(covs)==150L,!anyNA(covs),!anyNA(estimates),
      !anyDuplicated(covs[c("site","imputation","endpoint")]))
  # pool_full checks all 10 imputation records, positivity of each Rubin
  # variance and 5/21-site membership. Its temporary split exports are
  # superseded by the integrated outputs below.
  scratch <- tempfile("pool_",tmpdir=work)
  dir.create(scratch)
  on.exit(unlink(scratch,recursive=TRUE),add=TRUE)
  pooled <- pool_full(estimates,output_dir=scratch)
  omit <- omit_checks(pooled$cohort)
  key <- c("endpoint","contrast","metric","method")
  confirm_original(pooled$meta,"lmtp_meta",c("analysis",key))
  confirm_original(omit,"primary_omission",c("omitted",key))
  p <- pooled$meta
  orig <- c("alive_robust","alive_domain_reduced","alive_improved")
  stopifnot(setequal(omit$endpoint,orig),setequal(omit$omitted,cohorts),all(omit$k==4L),
            all(table(omit$endpoint,omit$contrast,omit$omitted)==4L),
            all(table(p$endpoint[p$analysis=="state3"])==12L))
  paths <- subset(p,analysis=="state3")
  totals <- subset(pooled$cohort,analysis=="state3" & metric=="rd" & contrast=="dual_step")
  ev <- tapply(totals$events,totals$endpoint,sum)
  stopifnot(all(ev[c(orig,"cf_partial","cf_to_pf_only","cf_to_ci_only")]==c(217,1136,1136,919,802,117)))
  write_table(estimates,"lmtp_imputations")
  write_table(covs,"joint_covariance")
  write_table(pooled$cohort,"lmtp_cohort")
  write_table(p,"lmtp_meta")
  write_table(omit,"primary_omission")
  write_table(paths,"cf_pathways")
  print(subset(p,method=="REML" & metric=="rd" & contrast=="dual_step",
               select=c(analysis,endpoint,estimate,lower,upper,p_value,i2)),digits=7)
  diagnostics <- do.call(rbind,lapply(jobs,function(job) {
    z <- read_fit(job)
    cbind(site=job$site,mode=job$mode,imputation=job$imputation,z$diag)
  }))
  stopifnot(nrow(diagnostics)==8500L,all(diagnostics$test>0L))
  saveRDS(diagnostics,file.path(work,"diagnostics.rds"))
  message(nrow(diagnostics)," outer-fold outcome fits; ",sum(diagnostics$errors),
          " individual learner errors. All ensembles and fluctuations validated.")
  invisible(TRUE)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(all(args %in% c("--resume","--collect")))
  denominators()
  if(!"--collect" %in% args) run_jobs("--resume" %in% args)
  collect_all()
}
