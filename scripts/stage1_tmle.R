data.table::setDTthreads(1L)
# Five-fold point-treatment LMTPs with one record per eligible interval.
source("scripts/stage1_impute.R")
s1_dir <- file.path(cache,"tmle")
s1_arms <- c("soc_ipsi","dig_ipsi","dual_step","natural","dual_natural")
s1_control <- function() lmtp::lmtp_control(.learners_trt_folds=2L,.learners_outcome_folds=2L)
# One smooth age term. Binary/categorical core predictors remain linear in this
# candidate. The forest and outcome GLM receive the full adjustment matrix.
screen.stagecore <- function(Y,X,...) {
  names(X) %in% c("age","sex","state_start2","state_start3","soc","dig","both",
                   "dual_score","cens","episode_k","soc_prev","dig_prev")
}
SL.stageforest <- function(...) SuperLearner::SL.ranger(...,num.trees=48L,
                                        min.node.size=20L,num.threads=1L,verbose=FALSE)
lib_out <- list("SL.mean","SL.glm","SL.stageforest",c("SL.gam","screen.stagecore"))
lib_trt <- list("SL.mean",c("SL.glm","screen.stagecore"),"SL.stageforest",
                c("SL.gam","screen.stagecore"))

setup_stage <- function() {
  stopifnot(as.character(packageVersion("lmtp"))=="1.5.4")
  options(ranger.num.threads=1L)
  data.table::setDTthreads(1L)
  suppressPackageStartupMessages({library(lmtp);library(SuperLearner);library(gam)})
  invisible(lapply(c("ranger","nnls","future","withr"),loadNamespace))
  future::plan(future::sequential)
  assign(".capture",new.env(parent=emptyenv()),envir=.GlobalEnv)
  # Collect split, convergence and prediction diagnostics. No changes to fitted
  # values or to on-disk packages. All futures in an outer worker are sequential.
  invisible(trace("cf_tmle",where=asNamespace("lmtp"),print=FALSE,exit=quote({
    rec <- get(".capture",envir=.GlobalEnv)
    rec$task <- task
    rec$pred <- returnValue()
  })))
  invisible(trace("fluc",where=asNamespace("lmtp"),print=FALSE,exit=quote({
    rec <- get(".capture",envir=.GlobalEnv)
    rec$conv <- c(rec$conv,isTRUE(returnValue()$converged) && all(is.finite(coef(returnValue()))))
  })))
  NULL
}
load_imp <- function(co,j) {
  # The chain file and assembled ten-draw object contain the same completions.
  a <- readRDS(chain_path(co,j))
  f <- imp_file(co)
  stopifnot(identical(a$source_md5,unname(tools::md5sum(f))),a$seed==seeds[j])
  d <- read_stage(f)
  d[names(a$x)] <- a$x
  derive(d)
}
adjustment <- function(d,history=TRUE) {
  vars <- c(conf,"state_start","episode_k",if (history) history_cols,
            if(length(unique(d$country))>1) "country")
  x <- d[vars]
  x <- x[vapply(x,function(y)length(unique(y))>1,logical(1))]
  cat <- intersect(names(x),c("state_start","state_prev","emp","smoke","bmi_cat","edu",
                             "episode_k","income_q","country"))
  x[cat] <- lapply(x[cat],factor)
  m <- model.matrix(~.,x)
  r <- qr(m)
  if (r$rank<ncol(m)) m <- m[,sort(r$pivot[seq_len(r$rank)]),drop=FALSE]
  out <- as.data.frame(m[,-1,drop=FALSE])
  stopifnot(nrow(out)==nrow(d),!anyNA(out))
  out
}
stage_folds <- function(id,seed) {
  # Same unstratified cluster assignment as lmtp 1.5.4, reconstructed independently.
  u <- unique(id)
  split <- withr::with_seed(seed,sample(seq_along(u)))
  v <- integer(length(u))
  v[split] <- rep(1:5,length.out=length(u))
  v[match(id,u)]
}
validate_fit <- function(fit,d,expected,endpoint) {
  rec <- get(".capture",envir=.GlobalEnv)
  folds <- rec$task$folds
  stopifnot(length(folds)==5L,length(rec$conv)==5L,all(rec$conv))
  for (j in seq_along(folds)) {
    f <- folds[[j]]
    stopifnot(identical(f$validation_set,which(expected==j)),
              identical(f$training_set,which(expected!=j)),
              !length(intersect(d$person_id[f$training_set],d$person_id[f$validation_set])))
  }
  q <- rec$pred$natural[,1]
  qd <- rec$pred$shifted[,1]
  w <- as.numeric(fit$density_ratios)
  phi <- qd + w*ifelse(d$cens==1,d$y-q,0)
  stopifnot(identical(fit$estimate@id,d$person_id),all(is.finite(c(q,qd,w,phi))),
            max(abs(phi-fit$estimate@eif))<1e-10, abs(mean(qd)-fit$estimate@x)<1e-10,
            all(w[d$cens==0]==0),sum(w)>0)
  coeff <- do.call(rbind,lapply(c(fit$fits_m,fit$fits_r),function(x)unname(x[[1]])))
  stopifnot(ncol(coeff)==4L,nrow(coeff)==10L,all(is.finite(coeff)),max(abs(rowSums(coeff)-1))<1e-6)
  diag <- data.frame(endpoint,fold=rep(1:5,2),model=rep(c("outcome","density"),each=5),
             SL.mean=coeff[,1],SL.glm=coeff[,2],SL.ranger=coeff[,3],SL.gam=coeff[,4],
             observed=sum(d$cens),events=sum(d$y,na.rm=TRUE),theta=mean(qd),mean_if=mean(phi)-mean(qd),
             max_ratio=max(w),effective_n=sum(w)^2/sum(w*w),target_converged=TRUE,
             person_overlap=0L)
  list(q=q,qd=qd,w=w,diag=diag)
}
stage_path <- function(job) file.path(s1_dir,paste0(paste(job$site,job$mode,job$imputation,
                                                    job$arm,sep="_"),".rds"))
fit_stage_arm <- function(job) {
  co <- job$cohort; mode <- job$mode; arm <- job$arm; j <- job$imputation
  path <- stage_path(job)
  d <- load_imp(co,j)
  if (mode=="country") d <- d[d$country==job$site,]
  rownames(d) <- NULL
  endpoint <- if(mode=="SA3") "survivor_improved" else "alive_improved"
  cflag <- if(mode=="SA3") "cens_surv" else "cens"
  a <- switch(arm,soc_ipsi="soc",dig_ipsi="dig",natural="soc",
              dual_step="dual_score",dual_natural="dual_score")
  x <- adjustment(d,mode!="SA4")
  other <- switch(a,soc="dig",dig="soc",dual_score=NULL)
  if(length(other)) x[[other]] <- d[[other]]
  dd <- cbind(d[c("person_id",a)],x,cens=d[[cflag]],y=d[[endpoint]])
  if(anyDuplicated(dd$person_id)) dd$._lmtp_id <- dd$person_id
  seed <- seeds[j]
  draw <- seed + 1000L*match(co,cohorts) + 50L*match(arm,s1_arms)
  shift <- switch(arm,soc_ipsi=,dig_ipsi=function(data,trt)
                    withr::with_seed(draw,lmtp::ipsi(2.0)(data,trt)),
                  dual_step=function(data,trt) pmin(data[[trt]]+1,2), NULL)
  expected <- stage_folds(dd$person_id,seed)
  rec <- get(".capture",envir=.GlobalEnv)
  rec$conv <- logical()
  rec$task <- rec$pred <- NULL
  warns <- character()
  out <- withCallingHandlers({
    set.seed(seed)
    fit <- lmtp::lmtp_tmle(data=dd,trt=a,outcome="y",baseline=names(x),cens="cens",
           shift=shift,mtp=TRUE,id="person_id",folds=5L,outcome_type="binomial",
           learners_trt=lib_trt,learners_outcome=lib_out,control=s1_control())
    pair <- setNames(list(validate_fit(fit,dd,expected,endpoint)),endpoint)
    if (mode %in% c("primary","country")) {
      # Treatment, censoring and folds are identical across co-primary endpoints.
      # Reuse their density ratios and run the same lmtp TMLE outcome stage.
      task <- rec$task
      dd$y <- d$alive_robust
      task$natural$y <- task$shifted$y <- dd$y
      rec$conv <- logical()
      q <- lmtp:::cf_tmle(task,fit$density_ratios,lib_out,s1_control(),function() NULL)
      robust <- lmtp:::theta_dr(task,q,fit$density_ratios,q$fits,fit$fits_r,arm,FALSE)
      pair$alive_robust <- validate_fit(robust,dd,expected,"alive_robust")
    }
    pair
  },warning=function(w) {
    warns <<- c(warns,conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  rec$task <- rec$pred <- NULL
  result <- list(job=job,pred=out,warnings=table(warns),vars=names(x),id=d$person_uid,
                 wave=d$episode_k,fold=expected)
  saveRDS(result,path,compress=FALSE)
  message(Sys.time()," done ",basename(path))
  NULL
}
stage_jobs <- function() {
  countries <- unique(read_stage(imp_file("SHARE"))$country)
  m <- expand.grid(cohort=cohorts,mode=c("primary","SA3","SA4"),imputation=1:10,
                   arm=s1_arms,stringsAsFactors=FALSE)
  m$site <- m$cohort
  # ELSA has no linked deaths. The survivor and primary analyses coincide.
  m <- m[!(m$cohort=="ELSA" & m$mode=="SA3"),]
  s <- expand.grid(cohort="SHARE",mode="country",imputation=1:10,
                   arm=s1_arms,site=countries,stringsAsFactors=FALSE)
  jobs <- rbind(m,s)
  jobs <- jobs[order(match(jobs$mode,c("primary","country","SA3","SA4")),
                     jobs$imputation,match(jobs$cohort,c("SHARE","HRS","MHAS","CHARLS","ELSA"))),]
  rownames(jobs)<-NULL
  split(jobs,seq_len(nrow(jobs)))
}
run_stage_jobs <- function(jobs,workers=8L,script="scripts/stage1_tmle.R",task="fit_stage_arm") {
  dir.create(s1_dir,showWarnings=FALSE,recursive=TRUE)
  cl <- parallel::makeCluster(workers,outfile=file.path(cache,paste0(task,".log")))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(s) {source(s);setup_stage()},script)
  ans <- parallel::parLapplyLB(cl,jobs,function(job,task) {
    tryCatch({get(task)(job);""},error=function(e) {
      msg <- paste(paste(job,collapse=" "),conditionMessage(e))
      message("ERROR ",msg)
      msg
    })
  },task,chunk.size=1L)
  bad <- unlist(ans)
  if (any(nzchar(bad))) stop(paste(unique(bad[nzchar(bad)]),collapse="\n"))
}
