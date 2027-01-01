data.table::setDTthreads(1L)
# Post-fit standardization. Scores are always indexed by the original episode
# order and centered at episode level before summation by independent person.
source("scripts/stage1_joint.R")
source("scripts/stage1_pool.R")

if_cov <- function(ic,id) {
  n <- length(id)
  centered <- sweep(as.matrix(ic),2L,colMeans(as.matrix(ic)),"-")
  sums <- rowsum(centered,id,reorder=FALSE)
  g <- nrow(sums)
  stopifnot(g>1L)
  crossprod(sums)*g/((g-1)*n^2)
}
score <- function(estimate,phi) {
  stopifnot(is.finite(estimate),estimate>0,estimate<1,all(is.finite(phi)))
  list(value=estimate,phi=phi)
}
target <- function(y,q,qd,w,update=TRUE) {
  stopifnot(all(is.finite(c(q,qd,w))),min(w)>=0,sum(w)>0,all(w[is.na(y)]==0))
  if (update) {
    # Conditional targeting with cross-fitted initial predictions. Solve the
    # weighted logistic intercept score directly without rounding or reweighting.
    i <- w>0
    stopifnot(length(unique(y[i]))==2L)
    bound <- function(p) pmin(1-1e-5,pmax(1e-5,p))
    eta <- qlogis(bound(q))
    f <- function(e) sum(w[i]*(y[i]-plogis(eta[i]+e)))/sum(w[i])
    eps <- uniroot(f,c(-60,60),tol=1e-11)$root
    stopifnot(abs(f(eps))<1e-8)
    q <- plogis(eta+eps)
    qd <- plogis(qlogis(bound(qd))+eps)
  }
  score(mean(qd),qd+w*ifelse(is.na(y),0,y-q))
}
context <- function(d,site,j,endpoint,analysis) {
  y <- d[[endpoint]]
  data.frame(analysis,endpoint,site,imputation=j,n=nrow(d),persons=length(unique(d$person_id)),
             observed=sum(!is.na(y)),events=sum(y,na.rm=TRUE),folds=5L,split_persons=0L)
}
pair_rows <- function(info,name,s,r,id) {
  a <- s$value; b <- r$value
  val <- c(a,b,a-b,log(a/b))
  phi <- cbind(s$phi,r$phi,s$phi-r$phi,s$phi/a-r$phi/b)
  se <- sqrt(diag(if_cov(phi,id)))
  stopifnot(all(is.finite(c(val,se))),all(se>0))
  cbind(info[rep(1,4),],data.frame(contrast=name,metric=c("theta_shift","theta_ref","rd","log_rr"),
       estimate=val,se=unname(se)))
}
groups <- function(d,mode,endpoint) {
  whole <- seq_len(nrow(d))
  if (mode!="primary") return(setNames(list(whole),mode))
  g <- list(primary=whole,state1=which(d$state_start==1),state2=which(d$state_start==2),
            state3=which(d$state_start==3),age50_64=which(d$age<65),age65_74=which(d$age>=65&d$age<75),
            age75plus=which(d$age>=75),male=which(d$sex==0),female=which(d$sex==1))
  if (endpoint=="alive_improved") {
    g$SA1 <- which(d$episode_k==1)
    g$SA5 <- which(d$age>=60)
    if(unique(d$cohort)=="ELSA") {
      stopifnot(identical(d$survivor_improved,d$alive_improved))
      g$SA3 <- whole
    }
  } else g$SA2 <- whole
  g
}
check_data <- function(z,d,j) {
  id <- d$person_id
  stopifnot(identical(z$fold,stage_folds(id,seeds[j])),
            length(unique(z$fold))==5L,identical(z$wave,d$episode_k),
            identical(z$id,d$person_uid),!anyDuplicated(unique(data.frame(id,fold=z$fold))$id))
}
warning_log <- function(x,job) {
  if (!length(x)) return(NULL)
  data.frame(job,warning=names(x),count=as.integer(x))
}
collect_policy <- function(job) {
  j <- job$imputation; co <- job$cohort; mode <- job$mode
  d <- load_imp(co,j)
  if(mode=="country") d <- d[d$country==job$site,]
  rows <- diag <- warn <- list()
  p <- setNames(lapply(s1_arms,function(a) {
    job$arm <- a
    file <- stage_path(job)
    z <- readRDS(file)
    check_data(z,d,j)
    stopifnot(z$job$arm==a,z$job$site==job$site,z$job$mode==mode,z$job$imputation==j)
    diag[[a]] <<- data.frame(site=job$site,mode,imputation=j,arm=a,
                        do.call(rbind,lapply(z$pred,"[[","diag")))
    warn[[a]] <<- warning_log(z$warnings,basename(file))
    z$pred
  }),s1_arms)
  for (endpoint in names(p[[1]])) {
    sets <- groups(d,mode,endpoint)
    for (analysis in names(sets)) {
      sel <- sets[[analysis]]
      y <- d[[endpoint]][sel]
      id <- d$person_id[sel]
      info <- context(d[sel,],job$site,j,if(analysis=="SA3")"survivor_improved" else endpoint,analysis)
      scores <- lapply(p,function(arms) {
        z <- arms[[endpoint]]
        target(y,z$q[sel],z$qd[sel],z$w[sel],update=length(sel)!=nrow(d))
      })
      for (a in head(s1_arms,3)) {
        ref <- if(a=="dual_step") "dual_natural" else "natural"
        rows[[length(rows)+1L]] <- pair_rows(info,a,scores[[a]],scores[[ref]],id)
      }
    }
  }
  est <- do.call(rbind,rows)
  if(mode=="primary" && co!="SHARE") {
    # Single-country cohorts already are separate national fits.
    country <- est[est$analysis=="primary",]
    country$analysis <- "country"
    country$site <- unique(d$country)
    est <- rbind(est,country)
  }
  list(est=est,diag=do.call(rbind,diag),warnings=do.call(rbind,warn))
}

# For an odds intervention q(g)=delta*g/(1+(delta-1)*g), include the
# propensity derivative. At delta=1 the score is the natural course AIPW.
delta_score <- function(y,a,g,pobs,m0,m1,delta) {
  den <- 1+(delta-1)*g
  q <- delta*g/den
  dm <- m1-m0
  m <- ifelse(a==1,m1,m0)
  w <- (!is.na(y))*(1+(delta-1)*a)/den/pobs
  phi <- m0+q*dm+w*ifelse(is.na(y),0,y-m)+delta*dm*(a-g)/den^2
  if (delta==1) stopifnot(max(abs(phi-(m+ifelse(is.na(y),0,(y-m)/pobs))))<1e-10)
  stopifnot(max(abs(q*(1-g)-delta*g*(1-q)))<1e-10)
  list(fit=score(mean(phi),phi),q=q,w=w)
}
joint_interaction <- function(fits,info,id) {
  mu <- vapply(fits,"[[",numeric(1),"value")
  ic <- do.call(cbind,lapply(fits,"[[","phi"))
  V <- if_cov(ic,id)
  excess <- sum(mu*c(1,-1,-1,1))
  reri <- excess/mu[1]
  b <- c(1,-1,-1,1)
  J <- rbind((b-c(reri,0,0,0))/mu[1],b)
  ses <- sqrt(diag(J%*%V%*%t(J)))
  stopifnot(all(is.finite(ses)),all(ses>0))
  est <- cbind(info[c(1,1),],data.frame(contrast="interaction",metric=c("reri","excess_rd"),
                          estimate=c(reri,excess),se=ses))
  covariance <- info[c("site","endpoint","imputation")]
  for(i in seq_along(mu)) {
    covariance[[paste0("mu",regime_names[i])]] <- mu[i]
    for(k in seq_along(mu))
      covariance[[paste0("cov",regime_names[i],"_",regime_names[k])]] <- V[i,k]
  }
  list(est=est,covariance=covariance)
}
collect_joint <- function(job) {
  co <- job$cohort; j <- job$imputation
  d <- load_imp(co,j)
  file <- joint_path(co,j)
  z <- readRDS(file)
  check_data(list(fold=z$fold,id=z$person_uid,wave=z$episode_k),d,j)
  g <- z$joint
  pobs <- pmax(0.01,z$obs)
  id <- d$person_id
  r <- d$dual_regime+1
  ii <- seq_len(nrow(d))
  estimates <- covmat <- support <- list()
  for (ep in c("alive_improved","alive_robust")) {
    y <- d[[ep]]
    info <- context(d,co,j,ep,"primary")
    m <- z[[ep]]
    observed_m <- m[cbind(ii,r)]
    for(a in c("soc","dig")) {
      # Toggle only the specified channel while holding the other fixed.
      i0 <- if(a=="soc") 1+2*d$dig else 1+d$soc
      i1 <- i0+if(a=="soc") 1 else 2
      g0 <- g[cbind(ii,i0)];g1 <- g[cbind(ii,i1)]
      stopifnot(all(g0+g1>0))
      prob <- g1/(g0+g1)
      res <- lapply(c(1,odds_grid),function(delta)
        delta_score(y,d[[a]],prob,pobs,m[cbind(ii,i0)],m[cbind(ii,i1)],delta))
      for(k in seq_along(odds_grid)) {
        name <- paste0(a,"_odds",round(odds_grid[k]*100))
        s <- res[[k+1]]
        estimates[[length(estimates)+1L]] <- pair_rows(info,name,s$fit,res[[1]]$fit,id)
        support[[length(support)+1L]] <- data.frame(site=co,imputation=j,endpoint=ep,contrast=name,
          obs_arm=sum(d$cens==1 & d[[a]]==1),mean_g=mean(prob),mean_policy=mean(s$q),
          pobs_floor=sum(z$obs<0.01),joint_floor=0L,max_ratio=max(s$w),effective_n=sum(s$w)^2/sum(s$w^2))
      }
    }
    # Four static interventions with a shared outcome regression including
    # S x D, joint propensity and censoring model. Fit separate fluctuations.
    fits <- lapply(1:4,function(k) {
      w <- d$cens*(r==k)/pobs/pmax(g[,k],.001)
      support[[length(support)+1L]] <<- data.frame(site=co,imputation=j,endpoint=ep,
        contrast=paste0("joint",regime_names[k]),obs_arm=sum(w>0),mean_g=mean(g[,k]),
        mean_policy=1,pobs_floor=sum(z$obs<.01),joint_floor=sum(g[,k]<.001),
        max_ratio=max(w),effective_n=sum(w)^2/sum(w^2))
      target(y,observed_m,m[,k],w)
    })
    for (k in 2:4) estimates[[length(estimates)+1L]] <-
      pair_rows(info,paste0("joint",regime_names[k]),fits[[k]],fits[[1]],id)
    excess <- joint_interaction(fits,info,id)
    estimates[[length(estimates)+1L]] <- excess$est
    covmat[[ep]] <- excess$covariance
  }
  list(est=do.call(rbind,estimates),covariance=do.call(rbind,covmat),
       diag=data.frame(site=co,imputation=j,z$diag),support=do.call(rbind,support),
       warnings=warning_log(z$warnings,basename(file)))
}

# Leave out each cohort in turn to assess the influence of incomplete histories,
# missing mortality linkage and sparse exposure. Always retain the main results.
omit_checks <- function(tab) {
  x <- subset(tab,analysis=="primary" & !metric %in% c("theta_shift","theta_ref"))
  xs <- split(x,interaction(x$endpoint,x$contrast,x$metric,drop=TRUE))
  do.call(rbind,lapply(xs,function(z) {
    do.call(rbind,lapply(cohorts,function(omit) {
      sub <- z[z$site!=omit,]
      stopifnot(nrow(sub)==4L)
      out <- do.call(rbind,lapply(c("REML","FE"),function(m) stage1_meta(sub$estimate,sub$total,m)))
      out$omitted <- omit
      out$endpoint <- z$endpoint[1]
      out$contrast <- z$contrast[1]
      out$metric <- z$metric[1]
      rr <- out$metric=="log_rr"
      for(nm in c("estimate","lower","upper")) {
        v <- out[[nm]]
        v[rr] <- exp(v[rr])
        out[[paste0("display_",nm)]] <- v
      }
      out$e_value <- out$e_ci <- NA_real_
      if (all(rr)) {
        E <- function(x) {r<-exp(abs(x));r+sqrt(r*(r-1))}
        out$e_value <- E(out$estimate)
        out$e_ci <- E(pmax(out$lower,pmin(0,out$upper)))
      }
      out
    }))
  }))
}

# mice stores a mean factor index, starting at one, for categorical variables.
# Record the corresponding level order and observed overlap of exposure pairs.
imputation_summary <- function(emit) {
  traces <- overlap <- list()
  for(co in cohorts) {
    d <- read_stage(imp_file(co))
    overlap[[co]] <- do.call(rbind,lapply(c(0L,sort(unique(d$episode_k))),function(k) {
      x <- if(k==0L) d else d[d$episode_k==k,]
      data.frame(cohort=co,episode=if(k==0L) "all" else as.character(k),n=nrow(x),
        social_pair=sum(complete.cases(x[c("soc","soc_prev")])),
        digital_pair=sum(complete.cases(x[c("dig","dig_prev")])),
        both_pairs=sum(complete.cases(x[c("soc","soc_prev","dig","dig_prev")])),
        observed_both_current=sum(complete.cases(x[c("soc","dig")])),
        observed_both_previous=sum(complete.cases(x[c("soc_prev","dig_prev")])))
    }))
    for (j in seq_along(seeds)) {
      a <- readRDS(chain_path(co,j))
      traces[[length(traces)+1L]] <- do.call(rbind,lapply(names(a$x),function(nm) {
        means <- as.numeric(a$means[nm,,1L])
        lev <- sort(unique(na.omit(d[[nm]])))
        ii <- is.na(d[[nm]])
        observed <- mean(match(a$x[[nm]][ii],lev))
        stopifnot(length(means)==5L,all(is.finite(means)),abs(means[5L]-observed)<1e-8)
        data.frame(cohort=co,imputation=j,seed=sprintf("0x%08x",seeds[j]),variable=nm,
                   n_missing=sum(ii),ordered_levels=paste(lev,collapse=" "),
                   iteration=seq_along(means),mean_level_index=means)
      }))
    }
  }
  emit(do.call(rbind,traces),"mi_trace")
  emit(do.call(rbind,overlap),"exposure_overlap")
}
collect_full <- function(workers=5L) {
  jobs <- stage_jobs()
  files <- vapply(jobs,stage_path,character(1))
  joint <- joint_jobs()
  allfiles <- c(files,vapply(joint,function(j) joint_path(j$cohort,j$imputation),character(1)))
  missing <- allfiles[!file.exists(allfiles)]
  if (length(missing)) stop(length(missing)," incomplete fits including ",paste(head(missing,3),collapse=", "))
  cl <- parallel::makeCluster(workers,outfile=file.path(cache,"collection.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/stage1_estimates.R");data.table::setDTthreads(1L);NULL})
  jobs <- Filter(function(x) x$arm=="natural",jobs)
  tab <- parallel::parLapplyLB(cl,jobs,collect_policy,chunk.size=2L)
  cross <- parallel::parLapplyLB(cl,joint,collect_joint,chunk.size=1L)
  join <- function(z,name) as.data.frame(data.table::rbindlist(lapply(z,"[[",name),use.names=TRUE))
  emit <- function(z,name) data.table::fwrite(z,paste0("results/stage1_",name,".csv"),nThread=1L,na="")
  estimates <- join(c(tab,cross),"est")
  stopifnot(nrow(estimates)==23440L,!anyNA(estimates))
  emit(estimates,"lmtp_imputations")
  emit(join(tab,"diag"),"lmtp_diagnostics")
  emit(join(cross,"diag"),"joint_diagnostics")
  emit(join(cross,"covariance"),"joint_covariance")
  emit(join(cross,"support"),"joint_support")
  emit(join(c(tab,cross),"warnings"),"learner_warnings")
  imputation_summary(emit)
  pooled <- pool_full(estimates)
  emit(omit_checks(pooled$cohort),"primary_omission")
  packages <- c("lmtp","ife","SuperLearner","gam","ranger","mice","metafor","nnls","msm","future","data.table")
  capture.output(sessionInfo(),sapply(packages,function(p) as.character(packageVersion(p))),
                 file="results/stage1_session.txt")
  invisible(pooled)
}
