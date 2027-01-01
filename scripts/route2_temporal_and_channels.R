data.table::setDTthreads(1L)
# Run after route2_domain_reduction.R. Only new tables are written here.
source("scripts/route2_domain_reduction.R")
seeds <- 0x0135296AL + 0:9
outcomes <- c("alive_robust","alive_domain_reduced")
supported <- setdiff(cohorts,"HRS")
bind <- function(x) as.data.frame(data.table::rbindlist(x,use.names=TRUE))
result_file <- function(stem) file.path(output,paste0("route2_",stem,".csv"))

# Wave 8 SHARE episodes use a field-by-field fallback to wave 6 in the
# main analysis. The lag analysis must be able to reject ALL fallbacks.
# Archive refits may use a row selection tied to the observed input digest.
direct_share <- function(d) {
  path <- result_file("share_wave7_eligibility")
  raw <- c("data_raw/SHARE_cov_extract.csv","data_raw/SHARE_cf4_death.zip")
  digest <- unname(tools::md5sum(imp_file("SHARE")))
  if(all(file.exists(raw))) {
    s <- data.table::fread(raw[1],select=c("merge_id","r7socyr","it004_w7"),
                          colClasses=c(merge_id="character"),data.table=FALSE)
    z <- unz(raw[2],"extract.csv",open="rb")
    on.exit(close(z))
    a <- data.table::fread(text=paste(readLines(z,warn=FALSE),collapse="\n"),
            select=c("merge_id","Cognitive_frailty_four_w7"),
            colClasses=c(merge_id="character"),data.table=FALSE)
    stopifnot(!anyDuplicated(s$merge_id),!anyDuplicated(a$merge_id))
    sx <- match(d$person_id,s$merge_id)
    ax <- match(d$person_id,a$merge_id)
    stopifnot(!anyNA(sx),!anyNA(ax))
    social <- s$r7socyr[sx]
    digital <- s$it004_w7[sx]
    state <- a$Cognitive_frailty_four_w7[ax]
    ii <- which(d$wave_start==8 & social %in% 0:1 & digital %in% c(1,5) & state %in% 0:3)
    stopifnot(all(d$state_prev[ii]==state[ii]),all(d$soc_prev[ii]==social[ii]),
              all(d$dig_prev[ii]==(digital[ii]==1)))
    write_table(data.frame(episode_row=ii,source_md5=digest),"share_wave7_eligibility")
  } else {
    idx <- read_stage(path)
    stopifnot(identical(unique(idx$source_md5),digest))
    ii <- idx$episode_row
  }
  stopifnot(length(ii)==1976L,!anyDuplicated(ii),all(ii %in% which(d$wave_start==8)),
            all(complete.cases(d[ii,history_cols])))
  d$wave_start==6 | seq_len(nrow(d)) %in% ii
}

# Spacing is nominal survey-year spacing among ascertained destinations.
interval_years <- function(d) {
  if(!nrow(d)) return(integer())
  co <- unique(d$cohort)
  dt <- switch(co,HRS=2L,SHARE=ifelse(d$wave_start==6,ifelse(d$wave_next==7,2L,4L),3L),
               CHARLS=ifelse(d$wave_start==2,2L,3L),ELSA=ifelse(d$wave_start==9,3L,2L),
               MHAS=3L)
  ifelse(is.na(d$wave_next),NA_integer_,dt)
}
select_history <- function() {
  ans <- list()
  keep <- list()
  for(co in cohorts) {
    d <- read_stage(imp_file(co))
    ok <- complete.cases(d[history_cols])
    exact <- if(co=="SHARE") ok & direct_share(d) else ok
    keep[[co]] <- which(exact & co %in% supported)
    u <- d[keep[[co]],]
    incident <- u$state_prev==0
    improving <- u$state_prev==3 & u$state_start %in% 1:2
    gap <- interval_years(u)
    stopifnot(!anyNA(u[c("age","sex","edu",history_cols)]),
              identical(is.na(gap),is.na(u$state_next)))
    ans[[co]] <- data.frame(site=co,total=nrow(d),
      social_pair=sum(complete.cases(d[c("soc","soc_prev")])),
      history=sum(ok),direct=sum(exact),supported=as.integer(co %in% supported),
      n=nrow(u),persons=length(unique(u$person_id)),observed=sum(u$cens),
      incident=sum(incident),persistent=sum(!incident & !improving),improving=sum(improving),
      gap2=sum(gap==2,na.rm=TRUE),gap3=sum(gap==3,na.rm=TRUE),gap4=sum(gap==4,na.rm=TRUE),
      current_both=sum(complete.cases(u[c("soc","dig")])),
      current_social=sum(!is.na(u$soc)),lag2=as.integer(co!="MHAS")*nrow(u),
      lag3=as.integer(co=="MHAS")*nrow(u))
  }
  tab <- bind(ans)
  tab <- rbind(tab,data.frame(site="All",as.list(colSums(tab[,-1]))))
  stopifnot(with(tab,all(n==incident+persistent+improving & observed==gap2+gap3+gap4)),
            tab$social_pair[1]==6L,tab$n[6]==20524L,tab$persons[6]==15800L)
  write_table(tab,"temporal_retention")
  print(tab)
  keep
}

# Incident impairment is identifiable from the indicators for prior state.
# The extra indicator in M2 separates 3 to {1,2} from other persistence.
screen.stagecore <- function(Y,X,...) {
  names(X) %in% c("age","sex","state_start2","state_start3","dual_score","cens",
                  "episode_k","soc_prev","dig_prev","momentum") |
    startsWith(names(X),"state_prev")
}
design <- function(d,model) {
  if(model=="M3") {
    # Previous age is back-calculated by the scheduled wave gap. Education
    # and sex are fixed harmonized variables. No imputed inputs are used.
    a <- d[c("age","sex","edu","episode_k","state_prev")]
    a$age <- a$age-if(unique(d$cohort)=="MHAS") 3 else 2
    if(length(unique(d$country))>1L) a$country <- d$country
    vars <- setdiff(names(a),c("age","sex"))
    a[vars] <- lapply(a[vars],factor)
    x <- as.data.frame(model.matrix(~.,a)[,-1,drop=FALSE])
  } else {
    x <- adjustment(d)
    if(model=="M2") x$momentum <- as.integer(d$state_prev==3 & d$state_start %in% 1:2)
  }
  stopifnot(nrow(x)==nrow(d),!anyNA(x),qr(cbind(1,as.matrix(x)))$rank==ncol(x)+1L)
  x
}

temporal_arm <- function(d,x,a,j,shifted) {
  dd <- cbind(data.frame(person_id=d$person_id,dual_score=a),x,cens=d$cens,y=d$alive_robust)
  if(anyDuplicated(dd$person_id)) dd$._lmtp_id <- dd$person_id
  expected <- stage_folds(dd$person_id,seeds[j])
  rec <- get(".capture",envir=.GlobalEnv)
  rec$conv <- logical()
  rec$task <- rec$pred <- NULL
  shift <- if(shifted) function(data,trt) pmin(data[[trt]]+1,2) else NULL
  set.seed(seeds[j])
  fit <- lmtp::lmtp_tmle(data=dd,trt="dual_score",outcome="y",baseline=names(x),cens="cens",
         shift=shift,mtp=TRUE,id="person_id",folds=5L,outcome_type="binomial",
         learners_trt=lib_trt,learners_outcome=lib_out,control=s1_control())
  first <- validate_fit(fit,dd,expected,outcomes[1])
  task <- rec$task
  dd$y <- d$alive_domain_reduced
  task$natural$y <- task$shifted$y <- dd$y
  rec$conv <- logical()
  q <- lmtp:::cf_tmle(task,fit$density_ratios,lib_out,s1_control(),function() NULL)
  f <- lmtp:::theta_dr(task,q,fit$density_ratios,q$fits,fit$fits_r,"dual_step",FALSE)
  second <- validate_fit(f,dd,expected,outcomes[2])
  stopifnot(identical(first$w,second$w))
  rec$task <- rec$pred <- NULL
  setNames(list(first,second),outcomes)
}

diagnostic <- function(co,model,name,j,w,w0,floor_g=NA_integer_,floor_obs=NA_integer_) {
  ess <- function(w) sum(w)^2/sum(w^2)
  data.frame(site=co,analysis=model,contrast=name,imputation=j,nonzero=sum(w>0),
    effective_n=ess(w),max_weight=max(w),mean_weight=mean(w),floor_g,floor_obs,
    sum_weight=sum(w),sum_squares=sum(w^2),ref_sum_weight=sum(w0),ref_sum_squares=sum(w0^2),
    ref_ess=ess(w0),ref_max_weight=max(w0))
}
temporal_job <- function(job,keep) {
  co <- job$cohort
  j <- job$imputation
  model <- job$analysis
  src <- if(model=="M3") read_stage(imp_file(co)) else load_imp(co,j)
  d <- define_y(src[keep[[co]],])
  rownames(d) <- NULL
  x <- design(d,model)
  a <- if(model=="M3") d$soc_prev+d$dig_prev else d$dual_score
  stopifnot(all(a %in% 0:2))
  warn <- character()
  fits <- withCallingHandlers(lapply(c(TRUE,FALSE),function(shifted)
        temporal_arm(d,x,a,j,shifted)),warning=function(w) {
          warn <<- c(warn,conditionMessage(w))
          invokeRestart("muffleWarning")
        })
  est <- bind(lapply(outcomes,function(ep) {
    z <- lapply(fits,function(f) {
      p <- f[[ep]]
      target(d[[ep]],p$q,p$qd,p$w,update=FALSE)
    })
    pair_rows(context(d,co,j,ep,model),"dual_step",z[[1]],z[[2]],d$person_id)
  }))
  diag <- diagnostic(co,model,"dual_step",j,fits[[1]][[1]]$w,fits[[2]][[1]]$w)
  diag$warnings <- sum(!grepl("was built under R version",warn,fixed=TRUE))
  if(length(warn)) message(co," ",j," ",model," ",paste(unique(warn),collapse=" | "))
  message(Sys.time()," Done ",co," ",j," ",model)
  list(est=est,diag=diag)
}

# No missing or imputed predictors enter M3. Fit this model once per cohort.
run_temporal <- function(keep) {
  jobs <- expand.grid(cohort=rev(supported),imputation=1:10,analysis=c("M1","M2","M3"),
                      stringsAsFactors=FALSE)
  jobs <- subset(jobs,analysis!="M3" | imputation==1)
  jobs <- jobs[order(jobs$cohort!="MHAS",jobs$imputation),]
  dir.create(work,showWarnings=FALSE,recursive=TRUE)
  workers <- max(1L,min(8L,as.integer(Sys.getenv("STAGE1_WORKERS",parallel::detectCores()-2L))))
  cl <- parallel::makeCluster(workers,outfile=file.path(work,"temporal.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/route2_temporal_and_channels.R");setup_stage()})
  ans <- parallel::parLapplyLB(cl,split(jobs,seq_len(nrow(jobs))),temporal_job,keep=keep,chunk.size=1L)
  list(est=bind(lapply(ans,"[[","est")),diag=bind(lapply(ans,"[[","diag")))
}

channel_job <- function(job) {
  co <- job$cohort
  j <- job$imputation
  d <- define_y(load_imp(co,j))
  z <- readRDS(joint_path(co,j))
  check_data(list(fold=z$fold,id=z$person_uid,wave=z$episode_k),d,j)
  ext <- readRDS(file.path(work,sprintf("%s_primary_%d_joint.rds",co,j)))
  stopifnot(ext$job$site==co,ext$job$imputation==j,ext$job$ep=="joint")
  m <- list(alive_robust=z$alive_robust,alive_domain_reduced=ext$m)
  g <- z$joint
  stopifnot(max(abs(rowSums(g)-1))<1e-10,all(is.finite(z$obs)),min(g)>=0)
  idx <- seq_len(nrow(d))
  a <- d$dual_regime+1L
  ii <- cbind(idx,a)
  w0 <- d$cens/pmax(z$obs,.01)
  # In the ordered vector (00,10,01,11), only 00 is sent to the first
  # specified channel. Every other natural arm is sent to 11.
  maps <- list(social_first_step=c(2L,4L,4L,4L),digital_first_step=c(3L,4L,4L,4L))
  weights <- detail <- list()
  for(nm in names(maps)) {
    gd <- g%*%diag(4L)[maps[[nm]],]
    stopifnot(max(abs(rowSums(gd)-1))<1e-10,
              max(abs(gd[,4]-(1-g[,1])))<1e-10)
    w <- w0*gd[ii]/pmax(.001,g[ii])
    weights[[nm]] <- w
    detail[[nm]] <- diagnostic(co,"channels",nm,j,w,w0,
                  sum(g[ii]<.001 & w>0),sum(z$obs<.01 & w>0))
    detail[[nm]]$warnings <- NA_integer_
  }
  est <- bind(lapply(outcomes,function(ep) {
    info <- context(d,co,j,ep,"channels")
    y <- d[[ep]]
    obs <- m[[ep]][ii]
    natural <- target(y,obs,obs,w0)
    f <- lapply(names(maps),function(nm) {
      qd <- m[[ep]][cbind(idx,maps[[nm]][a])]
      target(y,obs,qd,weights[[nm]])
    })
    bind(list(pair_rows(info,names(maps)[1],f[[1]],natural,d$person_id),
              pair_rows(info,names(maps)[2],f[[2]],natural,d$person_id),
              pair_rows(info,"social_minus_digital",f[[1]],f[[2]],d$person_id)))
  }))
  # Independent identity check: use identical normalized treatment and
  # ascertainment weights across event types before taking differences.
  sel <- which(d$state_start==3L & d$cens==1L)
  ev <- as.matrix(d[sel,c("alive_robust","cf_partial","alive_domain_reduced",
                     "cf_to_pf_only","cf_to_ci_only")])
  vals <- sapply(c("dual_step","dual_natural"),function(arm) {
    u <- readRDS(stage_path(list(site=co,mode="primary",imputation=j,arm=arm)))
    check_data(u,d,j)
    v <- u$pred$alive_robust$w[sel]
    stopifnot(all(v>=0),sum(v)>0)
    colSums(v*ev)/sum(v)
  })
  stopifnot(max(abs(vals[3,]-vals[1,]-vals[2,]))<1e-12,
            max(abs(vals[2,]-vals[4,]-vals[5,]))<1e-12)
  fixed <- data.frame(site=co,imputation=j,as.list(vals[,1]-vals[,2]))
  list(est=est,diag=bind(detail),fixed=fixed)
}

cf_check <- function(fixed) {
  x <- subset(read_stage(result_file("lmtp_cohort")),analysis=="state3" &
               contrast=="dual_step" & metric=="rd")
  x <- x[order(match(x$site,cohorts)),]
  fits <- lapply(c("alive_robust","cf_partial","alive_domain_reduced"),function(ep) {
    z <- x[x$endpoint==ep,]
    stopifnot(identical(z$site,cohorts))
    f <- stage1_meta(z$estimate,z$total,"REML")
    w <- 1/(f$tau2+z$total)
    list(rd=z$estimate,weight=w/sum(w),mu=f$estimate)
  })
  weights <- fits[[3]]$weight
  values <- function(k) {
    u <- fits[[k]]
    c(u$rd,sum(u$rd*weights),u$mu)
  }
  means <- function(ep) {
    vals <- vapply(cohorts,function(co) mean(fixed[[ep]][fixed$site==co]),numeric(1))
    c(vals,sum(vals*weights),NA)
  }
  tab <- data.frame(site=c(cohorts,"Common","Separate"),
        full=values(1),partial=values(2),any_rd=values(3),
        weight=c(weights,1,NA),full_weight=c(fits[[1]]$weight,1,NA),
        partial_weight=c(fits[[2]]$weight,1,NA),
        ipw_full=means("alive_robust"),ipw_partial=means("cf_partial"),
        ipw_any=means("alive_domain_reduced"))
  tab$sum_rd <- tab$full+tab$partial
  tab$gap <- tab$any_rd-tab$sum_rd
  stopifnot(abs(tab$gap[6]-sum(tab$gap[1:5]*weights))<1e-10,
            max(abs(tab$ipw_full+tab$ipw_partial-tab$ipw_any),na.rm=TRUE)<1e-10)
  write_table(fixed,"cf_shared_weights")
  write_table(tab,"cf_decomposition")
  print(tab,digits=6)
}

by_key <- function(d,cols,fn) {
  k <- do.call(paste,c(d[cols],sep="|"))
  bind(lapply(split(d,k),fn))
}
pool_new <- function(est,diag) {
  key <- c("analysis","endpoint","contrast","metric")
  counts <- c("n","persons","observed","events")
  tab <- by_key(est,c(key,"site"),function(z) {
    stopifnot(nrow(unique(z[counts]))==1L)
    if(z$analysis[1]=="M3") {
      stopifnot(nrow(z)==1L)
      b <- z$estimate
      s <- z$se
      v <- data.frame(m=1L,estimate=b,se=s,within=s^2,between=0,total=s^2,
                df=NA_real_,lower=b-qnorm(.975)*s,upper=b+qnorm(.975)*s,
                p_value=2*pnorm(-abs(b/s)))
    } else v <- stage1_rubin(z)
    cbind(z[1,c(key,"site",counts)],v)
  })
  meta <- by_key(subset(tab,metric=="rd"),key,function(z) {
    stopifnot(!anyDuplicated(z$site),
              setequal(z$site,if(z$analysis[1] %in% c("M0","channels")) cohorts else supported))
    sets <- if(z$analysis[1]=="channels") c("none","CHARLS","MHAS") else "none"
    bind(lapply(sets,function(omit) {
      y <- z[z$site!=omit,]
      bind(lapply(c("REML","FE"),function(method)
        cbind(z[1,key],omitted=omit,n=sum(y$n),persons=sum(y$persons),
              observed=sum(y$observed),events=sum(y$events),
              stage1_meta(y$estimate,y$total,method))))
    }))
  })
  support <- by_key(diag,c("analysis","site","contrast"),function(z) {
    cbind(z[1,c("site","analysis","contrast")],m=nrow(z),
          min_ess=min(z$effective_n),mean_ess=mean(z$effective_n),
          max_weight=max(z$max_weight),max_floor_g=max(z$floor_g),
          max_floor_obs=max(z$floor_obs),min_ref_ess=min(z$ref_ess),
          max_ref_weight=max(z$ref_max_weight))
  })
  write_table(est,"temporal_imputations")
  write_table(diag,"temporal_diagnostics")
  write_table(support,"temporal_support")
  write_table(tab,"temporal_cohort")
  write_table(meta,"temporal_meta")
  print(meta[c("analysis","contrast","endpoint","omitted","method","estimate","lower","upper")],digits=5)
}
collect_new <- function(temporal) {
  ch <- lapply(joint_jobs(),channel_job)
  cf_check(bind(lapply(ch,"[[","fixed")))
  m0 <- subset(read_stage(result_file("lmtp_imputations")),
               analysis=="primary" & endpoint %in% outcomes & contrast=="dual_step")
  m0$analysis <- "M0"
  est <- bind(c(list(temporal$est,m0),lapply(ch,"[[","est")))
  diag <- bind(c(list(temporal$diag),lapply(ch,"[[","diag")))
  stopifnot(nrow(est)==2272L,nrow(diag)==184L,all(est$folds==5L),
            all(est$split_persons==0L),!anyNA(est),all(est$se>0))
  pool_new(est,diag)
}
if(sys.nframe()==0L) {
  keep <- select_history()
  fits <- run_temporal(keep)
  collect_new(fits)
}
