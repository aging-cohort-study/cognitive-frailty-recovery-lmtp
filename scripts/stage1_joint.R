data.table::setDTthreads(1L)
# Shared cross-fitted nuisance bank for the four odds multipliers and joint TMLE.
source("scripts/stage1_tmle.R")
joint_dir <- file.path(cache,"joint")
joint_path <- function(co,j) file.path(joint_dir,paste0(co,"_",j,".rds"))
odds_grid <- c(1.25,1.5,2,3)
regime_names <- c("00","10","01","11")
joint_jobs <- function() {
  g <- expand.grid(cohort=c("SHARE","HRS","MHAS","CHARLS","ELSA"),
                   imputation=1:10,stringsAsFactors=FALSE)
  split(g,seq_len(nrow(g)))
}
joint_fold <- function(d,x,fold,h) {
  t <- fold!=h
  v <- !t
  o <- t & d$cens==1
  diag <- list()
  sl <- function(name,y,x,train,test) {
    fit <- SuperLearner::SuperLearner(Y=y[train],X=x[train,,drop=FALSE],newX=test,
        family=binomial(),id=d$person_id[train],SL.library=lib_out,cvControl=list(V=2L),
        env=environment(SuperLearner::SuperLearner))
    cf <- unname(fit$coef)
    pred <- as.numeric(fit$SL.predict)
    stopifnot(length(cf)==4L,abs(sum(cf)-1)<1e-6,all(is.finite(pred)),length(pred)==nrow(test),
              min(pred)>=-1e-10,max(pred)<=1+1e-10)
    diag[[name]] <<- data.frame(fold=h,model=name,ntrain=sum(train),
       SL.mean=cf[1],SL.glm=cf[2],SL.ranger=cf[3],SL.gam=cf[4],
       min_prediction=min(pred),max_prediction=max(pred),failures=sum(fit$errorsInCVLibrary)+sum(fit$errorsInLibrary))
    pmin(pmax(pred,0),1)
  }
  s <- d$soc; g <- d$dig
  xx <- data.frame(x,soc=s,dig=g,both=s*g)
  # Factor the joint law as P(S|W) P(D|S,W). Derive both conditional laws
  # from this same distribution, so odds policies and joint risks agree on support.
  ps <- sl("soc",s,x,t,x[v,])
  ds <- data.frame(x,soc=s)
  dquery <- rbind(transform(ds[v,],soc=0),transform(ds[v,],soc=1))
  pd <- matrix(sl("dig_given_soc",g,ds,t,dquery),ncol=2L)
  prob <- cbind((1-ps)*(1-pd[,1]), ps*(1-pd[,2]), (1-ps)*pd[,1], ps*pd[,2])
  stopifnot(max(abs(rowSums(prob)-1))<1e-10)
  p <- sl("observed",d$cens,xx,t,xx[v,])
  qx <- do.call(rbind,lapply(0:3,function(j) {
    z <- xx[v,];z$soc <- j%%2;z$dig <- j%/%2;z$both <- z$soc*z$dig;z
  }))
  y1 <- matrix(sl("alive_improved",d$alive_improved,xx,o,qx),ncol=4L)
  y2 <- matrix(sl("alive_robust",d$alive_robust,xx,o,qx),ncol=4L)
  list(rows=which(v),joint=prob,obs=p,alive_improved=y1,alive_robust=y2,
       diag=do.call(rbind,diag))
}
fit_joint <- function(job) {
  co <- job$cohort;j <- job$imputation
  d <- load_imp(co,j)
  x <- adjustment(d)
  fold <- stage_folds(d$person_id,seeds[j])
  stopifnot(length(unique(fold))==5L, !anyDuplicated(unique(data.frame(id=d$person_id,fold))$id))
  warns <- character()
  set.seed(seeds[j])
  fit <- withCallingHandlers(lapply(1:5,function(h) joint_fold(d,x,fold,h)),
    warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")})
  ix <- order(unlist(lapply(fit,"[[","rows")))
  fields <- c("joint","alive_improved","alive_robust")
  out <- setNames(lapply(fields,function(nm)do.call(rbind,lapply(fit,"[[",nm))[ix,]),fields)
  out$obs <- unlist(lapply(fit,"[[","obs"))[ix]
  out$diag <- do.call(rbind,lapply(fit,"[[","diag"))
  out$warnings <- table(warns)
  out$person_uid <- d$person_uid
  out$episode_k <- d$episode_k
  out$fold <- fold
  saveRDS(out,joint_path(co,j),compress=FALSE)
  message(Sys.time()," Joint ",co," ",j)
  NULL
}
