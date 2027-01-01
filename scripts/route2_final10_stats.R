data.table::setDTthreads(1L)
# Run at project root after the primary, domain-reduction and temporal analyses.
# --density and --estimates permit separate execution of the two independent steps.
source("scripts/route2_domain_reduction.R")
seeds <- 0x0135296AL + 0:9
stopifnot(length(seeds)==10L)
emit10 <- function(x,stem) write_table(x,paste0("final10_",stem))
read2 <- function(stem) read_stage(file.path(output,paste0("route2_",stem,".csv")))
endpoints10 <- c("alive_robust","alive_domain_reduced")
policies10 <- head(s1_arms,3L)

# Saved weights are already capped. Replay only the primary density learners
# with identical draws, fold assignments and learners, setting .trim to 1.
# Check every recapped value against both archived endpoints.
replay_ratio <- function(job) {
  co <- job$site; arm <- job$arm; j <- job$imputation
  d <- load_imp(co,j)
  rownames(d) <- NULL
  z <- readRDS(stage_path(job))
  check_data(z,d,j)
  a <- switch(arm,soc_ipsi="soc",dig_ipsi="dig",natural="soc",
              dual_step="dual_score",dual_natural="dual_score")
  x <- adjustment(d)
  other <- switch(a,soc="dig",dig="soc",dual_score=NULL)
  if(length(other)) x[[other]] <- d[[other]]
  stopifnot(identical(z$vars,names(x)))
  dd <- cbind(d[c("person_id",a)],x,cens=d$cens,y=d$alive_improved)
  if(anyDuplicated(dd$person_id)) dd$._lmtp_id <- dd$person_id
  draw <- seeds[j] + 1000L*match(co,cohorts) + 50L*match(arm,s1_arms)
  shift <- switch(arm,soc_ipsi=,dig_ipsi=function(data,trt)
                    withr::with_seed(draw,lmtp::ipsi(2.0)(data,trt)),
                  dual_step=function(data,trt) pmin(data[[trt]]+1,2), NULL)
  ctrl <- s1_control()
  trim <- ctrl$.trim
  stopifnot(trim==.999)
  ctrl$.trim <- 1
  set.seed(seeds[j])
  shifted <- lmtp:::make_shifted(dd[,c(a,"y",names(x),"cens","person_id")],a,"cens",shift,NULL)
  task <- lmtp:::LmtpTask$new(data=dd,shifted=shifted,A=a,Y="y",L=NULL,W=names(x),
            C="cens",D=NULL,k=Inf,id="person_id",outcome_type="binomial",folds=5L,
            weights=NULL,bounds=NULL)
  pb <- progressr::progressor(task$time_horizon * 5L * 2L)
  raw <- as.numeric(lmtp:::cf_density_ratios(task,lib_trt,TRUE,ctrl,pb)$density_ratios)
  capped <- pmin(raw,quantile(raw,trim))
  delta <- max(abs(capped-z$pred$alive_robust$w),abs(capped-z$pred$alive_improved$w))
  stopifnot(all(is.finite(raw)),min(raw)>=0,delta<1e-8)
  ess <- function(w) sum(w)^2/sum(w^2)
  # Retain only anonymous order statistics bracketing and above the cap
  # and two aggregate moments below it for independent ESS reconstruction.
  rank <- 1L+floor((length(raw)-1L)*trim)
  low <- sort(raw,partial=rank)
  top <- sort(low[rank:length(low)])
  other <- low[seq_len(rank-1L)]
  message(Sys.time()," replayed ",co," ",arm," ",j," delta ",delta)
  data.frame(site=co,arm,imputation=j,n=nrow(d),observed=sum(d$cens),
             max_raw=max(raw),max_trim=max(capped),ess_raw=ess(raw),ess_trim=ess(capped),
             n_capped=sum(raw>capped),max_abs_error=delta,
             other_sum=sum(other),other_squares=sum(other^2),
             upper_tail=paste(sprintf("%.17g",top),collapse=" "))
}
run_ratios <- function() {
  jobs <- Filter(function(x)x$mode=="primary", stage_jobs())
  stopifnot(length(jobs)==250L)
  cl <- parallel::makeCluster(max(1L,min(8L,as.integer(Sys.getenv("STAGE1_WORKERS",parallel::detectCores()-2L)))),
                              outfile=file.path(work,"final10_density.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{
    source("scripts/route2_final10_stats.R")
    init_worker()
    future::plan(future::sequential)
    NULL
  })
  ratio <- do.call(rbind,parallel::parLapplyLB(cl,jobs,replay_ratio,chunk.size=1L))
  stopifnot(nrow(ratio)==250L,all(ratio$ess_trim>=ratio$ess_raw-1e-7))
  emit10(ratio,"ratios")
  print(aggregate(cbind(max_raw,max_trim)~arm,ratio,max))
  print(aggregate(cbind(ess_raw,ess_trim)~arm,ratio,min))
}

# Restrict the existing cross-fitted predictions to ages >=65, fitting a new
# weighted logistic intercept for each arm, endpoint, cohort and completion.
retarget65 <- function(job) {
  j <- job$imputation
  d <- define_y(load_imp(job$cohort,j))
  b <- get_bank(job,d)
  p <- list(alive_robust=lapply(b,function(z) z$pred$alive_robust),
            alive_domain_reduced=read_fit(job)$p)
  sel <- which(d$age>=65)
  s <- d[sel,]
  stopifnot(length(sel)>0,all(vapply(s1_arms,function(a)
      identical(p[[1]][[a]]$w,p[[2]][[a]]$w),logical(1))))
  out <- list()
  for(ep in endpoints10) {
    info <- context(s,job$site,j,ep,"SA6")
    scores <- lapply(p[[ep]],function(z)
      target(s[[ep]],z$q[sel],z$qd[sel],z$w[sel],update=TRUE))
    for(a in policies10) {
      ref <- if(a=="dual_step") "dual_natural" else "natural"
      out[[length(out)+1L]] <- pair_rows(info,a,scores[[a]],scores[[ref]],s$person_id)
    }
  }
  do.call(rbind,out)
}

# The modified Knapp-Hartung multiplier uses the residual sum of squares at
# the fitted REML variance. The conventional homogeneity test uses FE weights.
reml_hk <- function(y,v) {
  a <- stage1_meta(y,v,"REML")
  w <- 1/(v+a$tau2)
  a$df <- a$k-1L
  a$q_re <- sum(w*(y-a$estimate)^2)
  a$hk_multiplier <- max(1,a$q_re/a$df)
  a$hk_se <- a$se*sqrt(a$hk_multiplier)
  a$hk_lower <- a$estimate-qt(.975,a$df)*a$hk_se
  a$hk_upper <- a$estimate+qt(.975,a$df)*a$hk_se
  a$hk_p <- 2*pt(-abs(a$estimate/a$hk_se),a$df)
  a
}
subset_summary <- function(z,label,omit="All",metric="rd") {
  if(omit!="All") z <- z[z$site!=omit,]
  stopifnot(nrow(z)>0,!anyDuplicated(z$site),length(unique(z$endpoint))==1L,
            length(unique(z$contrast))==1L)
  ans <- data.frame(analysis=label,omitted=omit,endpoint=z$endpoint[1],
                    contrast=z$contrast[1],metric=metric,n=sum(z$n),observed=sum(z$observed))
  if(nrow(z)==1L) {
    stopifnot(z$site=="HRS")
    return(cbind(ans,method="Rubin",k=1L,z[c("estimate","se","lower","upper","p_value","df")]))
  }
  fit <- reml_hk(z$estimate,z$total)
  if(metric=="hr") {
    for(f in c("estimate","lower","upper","hk_lower","hk_upper")) fit[[f]] <- exp(fit[[f]])
  }
  cbind(ans,fit)
}
pool10 <- function() {
  jobs <- Filter(function(j) j$mode=="primary" && j$ep=="alive_domain_reduced",make_jobs())
  stopifnot(length(jobs)==50L)
  imp <- do.call(rbind,lapply(jobs,retarget65))
  stopifnot(nrow(imp)==1200L,!anyNA(imp))
  scratch <- tempfile("pool10_",tmpdir=work)
  dir.create(scratch)
  on.exit(unlink(scratch,recursive=TRUE),add=TRUE)
  sa6 <- pool_full(imp,output_dir=scratch)$cohort
  stopifnot(nrow(sa6)==120L)
  emit10(imp,"imputations")
  emit10(sa6,"cohort")
  old <- read2("lmtp_cohort")
  lagged <- read2("temporal_cohort")
  msm <- read_stage("results/msm_hazards.csv")
  rows <- list()
  add <- function(...) rows[[length(rows)+1L]] <<- subset_summary(...)
  for(ep in endpoints10) {
    for(a in policies10) {
      p <- subset(old,analysis=="primary" & contrast==a & endpoint==ep & metric=="rd")
      u <- subset(sa6,contrast==a & endpoint==ep & metric=="rd")
      stopifnot(sum(u$n)==43790L,sum(p$n)==56617L)
      add(p,"primary")
      add(u,"SA6")
      add(p,"SA7","ELSA")
      add(u,"SA6_SA7","ELSA")
      add(subset(p,site=="HRS"),"HRS_full")
      add(subset(u,site=="HRS"),"HRS_age65")
    }
    s <- subset(old,analysis=="state3" & contrast=="dual_step" & endpoint==ep & metric=="rd")
    stopifnot(sum(s$n)==4953L)
    for(omit in c("All",cohorts)) add(s,"state3",omit)
    lag <- subset(lagged,analysis=="M3" & contrast=="dual_step" & endpoint==ep & metric=="rd")
    stopifnot(sum(lag$n)==20524L)
    add(lag,"M3")
  }
  hazards <- transform(msm,site=cohort,estimate=log_hr,total=se^2,endpoint=transition_class,
                       contrast=regime,n=NA_integer_,observed=NA_integer_)
  for(trans in unique(hazards$endpoint)) {
    z <- subset(hazards,endpoint==trans & contrast=="both")
    add(z,"msm","All","hr")
    add(z,"msm","CHARLS","hr")
  }
  out <- as.data.frame(data.table::rbindlist(rows,use.names=TRUE,fill=TRUE))
  stopifnot(nrow(out)==58L,!anyDuplicated(out[c("analysis","endpoint","contrast","omitted")]))
  for(f in c("pooled","without_charls")) {
    omit <- if(f=="pooled") "All" else "CHARLS"
    ref <- subset(read_stage(paste0("results/msm_hazards_",f,".csv")),regime=="both" & method=="REML")
    z <- subset(out,analysis=="msm" & omitted==omit)
    z <- z[match(ref$transition_class,z$endpoint),]
    stopifnot(max(abs(z$estimate-ref$hr),abs(z$lower-ref$lower),abs(z$upper-ref$upper))<1e-8)
  }
  emit10(out,"meta")
  print(subset(out,contrast %in% c("dual_step","both"),
               select=c(analysis,omitted,endpoint,n,estimate,lower,upper,i2,hk_lower,hk_upper,hk_p)),
        digits=5,row.names=FALSE)
}
channel_counts <- function(population,observed,completed,mi=NULL) {
  stopifnot(identical(observed$person_uid,completed$person_uid))
  count <- function(score) {
    f <- tabulate(score+1L,nbins=3L)
    c(f,sum(f[1:2]))
  }
  do.call(rbind,lapply(c("All",cohorts),function(site) {
    sel <- which(site=="All" | observed$cohort==site)
    n <- length(sel)
    obs <- count(observed$dual_score[sel])
    den <- sum(obs[1:3])
    c1 <- count(completed$dual_score[sel])
    stopifnot(sum(c1[1:3])==n,den>0)
    multiple <- if(is.null(mi)) rep(NA_real_,4L) else
      rowMeans(vapply(mi,function(z)count(z[sel]),numeric(4L)))
    data.frame(population,site,n,observed=den,
        n0=obs[1],n1=obs[2],n2=obs[3],shifted=obs[4],
        pct0=100*obs[1]/den,pct1=100*obs[2]/den,pct2=100*obs[3]/den,pct_shifted=100*obs[4]/den,
        c0=c1[1],c1=c1[2],c2=c1[3],c_shifted=c1[4],
        c_pct0=100*c1[1]/n,c_pct1=100*c1[2]/n,c_pct2=100*c1[3]/n,c_pct_shifted=100*c1[4]/n,
        mi_pct0=100*multiple[1]/n,mi_pct1=100*multiple[2]/n,mi_pct2=100*multiple[3]/n,
        mi_pct_shifted=100*multiple[4]/n)
  }))
}
describe10 <- function() {
  bl <- read_stage("data_clean/ALL5_baseline_observed.csv")
  comp <- read_stage("data_clean/ALL5_baseline_completed.csv")
  comp <- comp[match(bl$person_uid,comp$person_uid),]
  s <- bl$state_start>0
  d <- do.call(rbind,lapply(cohorts,function(co) read_stage(imp_file(co))))
  mi <- lapply(seq_along(seeds),function(j)
    unlist(lapply(cohorts,function(co) load_imp(co,j)$dual_score)))
  c1 <- transform(d,dual_score=mi[[1]])
  cf <- d$state_start==3L
  draw_counts <- do.call(rbind,lapply(seq_along(mi),function(j)
    do.call(rbind,lapply(cohorts,function(site)
      do.call(rbind,lapply(c("intervals","state3"),function(population) {
        sel <- d$cohort==site & (population=="intervals" | cf)
        z <- tabulate(mi[[j]][sel]+1L,nbins=3L)
        stopifnot(sum(z)==sum(sel))
        data.frame(population,site,imputation=j,n=sum(sel),n0=z[1],n1=z[2],n2=z[3])
      }))))))
  emit10(draw_counts,"channel_imputations")
  dist <- rbind(channel_counts("baseline",bl,comp),
    channel_counts("baseline_impaired",bl[s,],comp[s,]),
    channel_counts("intervals",d,c1,mi),
    channel_counts("state3",d[cf,],c1[cf,],lapply(mi,function(z) z[cf])))
  support <- subset(dist,population=="state3" & site=="CHARLS")
  stopifnot(nrow(support)==1L,with(support,n==488 & n1==150 & n2>0 & n2<5 & n0+n1+n2==n))
  emit10(dist,"channels")
  print(subset(dist,site=="All"),digits=5,row.names=FALSE)
  strata <- split(d,list(d$cohort,ifelse(d$age>=65,"65plus","50_64")))
  strata <- do.call(rbind,lapply(strata,function(z)
    data.frame(site=z$cohort[1],age_band=ifelse(z$age[1]>=65,"65plus","50_64"),
      n=nrow(z),known=sum(z$cens),living=sum(z$cens_surv),
      deaths=sum(z$state_next==4,na.rm=TRUE),pct_known=100*mean(z$cens))))
  h <- subset(strata,site=="HRS")
  stopifnot(all(strata$known==strata$living+strata$deaths),
            all(h$n==c(1102,13853)),all(h$known==c(58,11650)),h$deaths[1]==41L)
  emit10(strata,"age")
  print(h)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(all(args %in% c("--estimates","--density")))
  if(!length(args) || "--estimates" %in% args) {
    describe10()
    pool10()
  }
  if(!length(args) || "--density" %in% args) run_ratios()
}
