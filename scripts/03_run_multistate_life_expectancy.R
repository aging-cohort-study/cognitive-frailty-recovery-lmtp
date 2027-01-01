data.table::setDTthreads(1L)
# Run from project root. No external data retrieval.
suppressPackageStartupMessages({library(msm);library(data.table)})
setDTthreads(1L)
cohorts <- c("HRS","SHARE","CHARLS","MHAS")
regimes <- c("neither","social_only","digital_only","both")
labels <- c("Robust","Physical_frailty","Cognitive_impairment","Cognitive_frailty","Death")
output <- "results/msm_models"
dir.create(output, showWarnings=FALSE, recursive=TRUE)
dir.create("internal/msm", showWarnings=FALSE, recursive=TRUE)

read_panel <- function(k) {
  file <- file.path("data_clean", if(k==5L) "ALL4_msm_panel_5state.csv" else "ALL5_msm_panel_4state.csv")
  d <- fread(file, colClasses=list(character="person_uid"), na.strings=c("","NA"), showProgress=FALSE)
  setorder(d,cohort,person_uid,time_years)
  stopifnot(all(d$state %in% 1:k), all(d[!duplicated(person_uid),time_years]==0),
            all(d[duplicated(person_uid),time_years]>0),
            all(d[, .N, by=person_uid]$N>=2), !anyDuplicated(d[,.(person_uid,time_years)]))
  if(k==5L) {
    stopifnot(!any(d[duplicated(person_uid,fromLast=TRUE),state]==5L),
              all(d$sex_num %in% 0:1), all(d$edu_num %in% 1:3),
              all(d$dual_regime_base %in% 0:3),
              all(d$dual_regime_base == d$soc_base+2*d$dig_base))
  }
  d
}

transition_table <- function(d,k) {
  p <- copy(d)
  p[,from_state:=shift(state)]
  tabs <- p[duplicated(person_uid), .(n=.N), by=.(cohort,from_state,to_state=state)]
  all <- CJ(cohort=unique(p$cohort),from_state=1:4,to_state=1:k)
  x <- merge(all, tabs[,.(cohort,from_state,to_state,n)], all.x=TRUE, by=c("cohort","from_state","to_state"))
  x[is.na(n),n:=0L]
  x[,fraction:=n/sum(n),by=.(cohort,from_state)]
  stopifnot(sum(x$n)==nrow(d)-uniqueN(d$person_uid))
  fwrite(x, sprintf("results/msm_transitions_%dstate.csv",k))
}

prepare_msm <- function(p) {
  d <- copy(p)
  setorder(d,person_uid,time_years)
  # radyear has annual resolution. Use the midpoint of the reported year
  # on the calendar-year axis. Multi-year fieldwork can register a death
  # beyond the nominal wave year. A date before a known living assessment
  # cannot be treated as exact, so keep that observation as panel death.
  d[, time_years:=as.numeric(time_years)]
  d[, prev:=shift(time_years)]
  d[, known:=state==5L & !is.na(radyear)]
  d[, nominal:=time_years]
  d[, year_time:=radyear - year_base]
  d[, consistent:=known & year_time+0.5>prev]
  d[consistent==TRUE, time_years:=year_time+0.5]
  d[,type:=ifelse(consistent,3L,1L)]
  stopifnot(all(d[duplicated(person_uid), time_years>prev]))
  d[,id:=match(person_uid,unique(person_uid))]
  d[,age10:=(age_base+time_years-65)/10]
  d[,female:=sex_num]
  d[,education:=edu_num-1]
  for (j in 1:3) d[,(regimes[j+1]):=as.integer(dual_regime_base==j)]
  d
}

edge_spec <- function(q) {
  ix <- which(t(q)>0,arr.ind=TRUE)
  a <- ix[,2]
  b <- ix[,1]
  cls <- ifelse(b==5L, "mortality", ifelse(a==4L,"cf_reversion",
          ifelse(b==1L,"single_to_robust",
          ifelse(a==1L | b==4L,"deterioration","single_exchange"))))
  adj <- ifelse(cls=="mortality","mortality",ifelse(cls %in% c("cf_reversion","single_to_robust"),
                "recovery", ifelse(cls=="single_exchange","single_exchange","deterioration")))
  data.frame(from_state=a,to_state=b,transition_class=cls,adjustment_class=adj)
}

init_q <- function(d) {
  # State-specific observed frequencies supply conservative initial rates.
  src <- d[duplicated(person_uid, fromLast=TRUE),state]
  dst <- d[duplicated(person_uid),state]
  counts <- as.matrix(table(factor(src,levels=1:4),factor(dst,levels=1:5)))
  time <- d[duplicated(person_uid),time_years-prev]
  exposure <- as.numeric(rowsum(time,src))
  q <- matrix(0,5,5)
  q[1:4,] <- (counts+0.5)/exposure
  diag(q) <- 0
  q
}

fit_attempt <- function(d, q, shared=FALSE, reltol=1e-9, shared_death=FALSE) {
  e <- edge_spec(q)
  g <- match(e$transition_class,unique(e$transition_class))
  adj <- match(e$adjustment_class,unique(e$adjustment_class))
  if(shared) {
    # A common recovery effect is identifiable even with no CF-origin
    # transitions in one exposure regime. Distinct baseline rates remain.
    g[e$transition_class=="cf_reversion"] <- g[which(e$transition_class=="single_to_robust")[1]]
  }
  con <- list(age10=adj,female=adj,education=adj,social_only=g,digital_only=g,both=g)
  qcon <- seq_len(nrow(e))
  if(shared_death) {
    # Where one baseline single-domain mortality intensity is driven to
    # zero, borrow a common rate for the two single-domain impairment states.
    idx <- which(e$from_state %in% 2:3 & e$to_state==5L)
    qcon[idx] <- min(idx)
  }
  model <- msm::msm(state~time_years, subject=id, data=d, qmatrix=q, obstype=type,
      covariates=~age10+female+education+social_only+digital_only+both,
      constraint=con, qconstraint=qcon, center=TRUE, method="BFGS", use.deriv=TRUE, hessian=TRUE, na.action=na.fail,
      control=list(fnscale=max(50,nrow(d)/30),maxit=350,trace=1,REPORT=10,reltol=reltol))
  model
}

# Numerical model-selection rule is fixed before examining effect directions.
# First allow all direct transitions. If the direct jumps are unidentified,
# permit two-domain changes via intermediate states within an observation gap.
candidate_graph <- function(q,attempt) {
  if(attempt>=2) q[cbind(c(1,4,2,3),c(4,1,3,2))] <- 0
  q
}
model_errors <- function(m) {
  if(inherits(m,"error")) return(conditionMessage(m))
  problem <- character()
  if(m$opt$convergence!=0L) problem <- c(problem,"optimizer did not converge")
  if(!m$foundse) problem <- c(problem,"nonpositive Hessian")
  if(!all(is.finite(m$estimates))) problem <- c(problem,"nonfinite coefficients")
  if(m$foundse && (!all(is.finite(m$covmat)) || max(sqrt(diag(m$covmat)))>3))
    problem <- c(problem,"weak identification: log-parameter SE exceeds 3")
  if(m$foundse && all(is.finite(m$covmat))) {
    z <- m$deriv * sqrt(diag(m$covmat)[m$paramdata$optpars]) / 2
    if (max(abs(z))>.10) problem <- c(problem,"large scaled likelihood score")
  }
  paste(problem, collapse=" | ")
}

fit_cohort <- function(co,first=1L) {
  log <- file.path("internal/msm", paste0(co,".log"))
  sink(log, split=FALSE,append=first>1L)
  on.exit(sink())
  p <- read_panel(5L)[cohort==co]
  d <- prepare_msm(p)
  q0 <- init_q(d)
  st <- list()
  if(first>1L){
    old <- fread(file.path(output,paste0(co,"_attempts.csv")))
    st <- lapply(seq_len(first-1L),function(ii) old[ii])
  }
  for (attempt in first:5) {
    warning_log <- character()
    q <- candidate_graph(q0,attempt)
    print(Sys.time());print(q)
    tick <- proc.time()[[3]]
    m <- tryCatch(withCallingHandlers(fit_attempt(d,q,
       shared=(attempt %in% c(3L,5L)),shared_death=(attempt>=4L),
       reltol=if(attempt>=3) 1e-11 else 1e-9),
       warning=function(w) {
         warning_log <<- c(warning_log,conditionMessage(w))
         invokeRestart("muffleWarning")
       }), error=identity)
    elapsed <- proc.time()[[3]]-tick
    issue <- model_errors(m)
    print(Sys.time());print(issue)
    score <- if(!inherits(m,"error") && m$foundse)
      max(abs(m$deriv*sqrt(diag(m$covmat)[m$paramdata$optpars])))/2 else NA_real_
    st[[attempt]] <- data.frame(cohort=co,attempt=attempt,edges=sum(q>0),
       elapsed_s=elapsed,accepted=!nzchar(issue),warning_count=length(warning_log),
       warning_text=paste(unique(warning_log),collapse=" | "),reason=issue,scaled_score=score)
    fwrite(rbindlist(st),file.path(output,paste0(co,"_attempts.csv")))
    if(!inherits(m,"error")){
      print(m$estimates);print(m$deriv)
      if(m$foundse) print(sqrt(diag(m$covmat)))
    }
    saveRDS(m,file.path(output,paste0(co,"_attempt",attempt,".rds")))
    if(!nzchar(issue))break
  }
  if(nzchar(issue)) stop(co,": ",issue)
  spec <- edge_spec(q)
  diag <- data.frame(cohort=co,persons=uniqueN(p$person_uid),observations=nrow(p),
       intervals=nrow(p)-uniqueN(p$person_uid),deaths=sum(d$state==5),
       known_death_year=sum(d$known),exact_likelihood=sum(d$type==3),
       after_nominal=sum(d$known & d$year_time>d$nominal),shared_recovery=(attempt %in% c(3L,5L)),
       shared_single_mortality=(attempt>=4L),
       year_conflict=sum(d$known & !d$consistent),panel_deaths=sum(d$state==5L & d$type==1L),
       graph=if(attempt==1L)"fully_connected" else "one_domain",attempt=attempt,
       n_edges=nrow(spec),n_parameters=length(m$paramdata$optpars),
       convergence=m$opt$convergence,foundse=m$foundse,minus2loglik=m$minus2loglik,
       max_scaled_score=score,min_hessian_eigenvalue=min(eigen(m$opt$hessian,symmetric=TRUE,only.values=TRUE)$values),
       max_log_se=max(sqrt(diag(m$covmat))),min_age=min(d$age_base),max_age=max(d$age_base))
  fwrite(diag,file.path(output,paste0(co,"_diagnostics.csv")))
  print(diag)
  export_model(m,spec,co)
  TRUE
}

export_model <- function(m,spec,co) {
  nm <- c("log_rate",m$qcmodel$covlabels)
  e <- nrow(spec)
  # msm 1.9 stores constrained coefficients as repeated entries in
  # transition-major order within each covariate block.
  ix <- m$paramdata$optpars
  free <- m$estimates[ix]
  V <- m$covmat[ix,ix,drop=FALSE]
  idx <- matrix(m$paramdata$constr, nrow=e,dimnames=list(NULL,nm))
  stopifnot(all(m$estimates==free[as.vector(idx)]), identical(nm,c("log_rate","age10","female","education",regimes[-1])))
  qref <- m$Qmatrices$baseline
  stopifnot(max(abs(qref[cbind(spec$from_state,spec$to_state)]-exp(m$estimates[1:e])))<1e-8)
  pars <- data.frame(index=seq_along(ix),parameter=rep(nm,each=e)[ix],
                     estimate=as.numeric(free),se=sqrt(diag(V)))
  for (obj in c("pars","idx","V")) {
    tab <- switch(obj, pars=pars,idx=cbind(spec,as.data.frame(idx)),V=as.data.frame(V))
    fwrite(tab,file.path(output,paste0(co,"_",obj,".csv")))
  }
  fwrite(as.data.frame(as.list(m$qcmodel$covmeans)),
         file.path(output,paste0(co,"_center.csv")))
  h <- rbindlist(lapply(regimes[-1],function(r) {
    i <- idx[,r]
    b <- free[i]
    se <- sqrt(diag(V))[i]
    data.frame(cohort=co,spec,regime=r,log_hr=b,se=se,hr=exp(b),
      lower=exp(b-qnorm(.975)*se),upper=exp(b+qnorm(.975)*se),p_value=2*pnorm(-abs(b/se)))
  }))
  fwrite(h,file.path(output,paste0(co,"_edges.csv")))
}

run_estimation <- function() {
  transition_table(read_panel(5L),5L)
  transition_table(read_panel(4L),4L)
  cl <- parallel::makeCluster(4L,outfile="internal/msm/workers.log")
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/03_run_multistate_life_expectancy.R");NULL})
  ok <- parallel::parLapply(cl,cohorts,fit_cohort)
  stopifnot(all(unlist(ok)))
}

# Share the verified intercept-only REML profile search and metafor estimation
# with the episode analysis. Hazards are pooled on the log scale.
source("scripts/stage1_pool.R")
pool_msm <- function(y,se,hazard=FALSE) {
  stopifnot(length(y)==length(se), length(y)>=2, all(is.finite(y)), all(is.finite(se)), min(se)>0)
  result <- rbindlist(lapply(c("REML","FE"),function(method) stage1_meta(y,se^2,method)))
  if (hazard) {
    setnames(result,"estimate","log_hr")
    result[,c("hr","lower","upper"):=list(exp(log_hr),exp(lower),exp(upper))]
  }
  result
}

pool_all <- function() {
  combine <- function(stem) rbindlist(lapply(cohorts,function(co)
    fread(file.path(output,paste0(co,"_",stem,".csv")))),fill=TRUE)
  diag <- combine("diagnostics")
  diag[,shared_single_mortality:=attempt>=4L]
  diag[,model_id:=paste0(cohort,"_attempt",attempt)]
  diag[,c("optimizer","age_term","educational_term","reference_regime","baseline_draw"):=
       list("BFGS","attained_age_at_interval_start_per_decade","ordinal_per_category","neither",1L)]
  setcolorder(diag,c("cohort","model_id","attempt","graph","shared_recovery","shared_single_mortality"))
  stopifnot(all(diag$convergence==0L),all(diag$foundse),all(diag$min_hessian_eigenvalue>0))
  fwrite(diag,"results/msm_diagnostics.csv")
  fwrite(combine("attempts"),"results/msm_fit_attempts.csv")
  p <- read_panel(5L)
  p[,regime:=regimes[dual_regime_base+1L]]
  n <- p[,.(persons=uniqueN(person_uid),
            intervals=.N-uniqueN(person_uid), deaths=sum(state==5L),
            known_year=sum(state==5L & !is.na(radyear)),
            n_cf_start=sum(state==4L & duplicated(person_uid,fromLast=TRUE)),
            n_single_start=sum(state %in% 2:3 & duplicated(person_uid,fromLast=TRUE))),
         by=.(cohort,regime)]
  fwrite(n,"results/msm_regime_support.csv")
  edges <- combine("edges")
  edges[,model_id:=diag$model_id[match(cohort,diag$cohort)]]
  fwrite(edges,"results/msm_transition_hazards.csv")
  # Exchange between the two single-domain states is retained in the full
  # edge output only. It is not part of either progression or recovery.
  hazard <- unique(edges[transition_class!="single_exchange",
            .(cohort,transition_class,regime,log_hr,se,hr,lower,upper,p_value)])
  stopifnot(nrow(hazard)==48L, !anyDuplicated(hazard[,.(cohort,transition_class,regime)]))
  fwrite(hazard,"results/msm_hazards.csv")
  pooled <- hazard[,pool_msm(log_hr,se,TRUE),by=.(transition_class,regime)]
  fwrite(pooled,"results/msm_hazards_pooled.csv")
  distinct <- diag[shared_recovery==FALSE,cohort]
  if(length(distinct)>=2L && length(distinct)<length(cohorts)) {
    specific <- hazard[cohort %in% distinct & transition_class %in% c("cf_reversion","single_to_robust"),
                       pool_msm(log_hr,se,TRUE),by=.(transition_class,regime)]
    fwrite(specific,"results/msm_unshared_recovery_pooled.csv")
  }
  le <- fread("results/msm_life_expectancy.csv")
  stopifnot(nrow(le)==1680L,all(le$B==500L))
  pool_le <- le[,pool_msm(estimate,se),by=.(age,start,regime,contrast,measure)]
  pool_le[,B:=500L]
  fwrite(pool_le,"results/msm_life_expectancy_pooled.csv")
  # The CHARLS digital strata have very few CF-origin assessments or deaths.
  # Re-estimate the meta-analysis leaving that cohort out and retain both.
  le3 <- le[cohort!="CHARLS",pool_msm(estimate,se),by=.(age,start,regime,contrast,measure)]
  le3[,B:=500L]
  fwrite(le3,"results/msm_life_expectancy_without_charls.csv")
  hr3 <- hazard[cohort!="CHARLS",pool_msm(log_hr,se,TRUE),by=.(transition_class,regime)]
  fwrite(hr3,"results/msm_hazards_without_charls.csv")
}

main <- function() {
  what <- commandArgs(trailingOnly=TRUE)
  if(!length(what)) what <- c("models","lifetable","pool")
  stopifnot(all(what %in% c("models","lifetable","pool")))
  if("models" %in% what) run_estimation()
  if("lifetable" %in% what) {
    py <- Sys.getenv("MSM_PYTHON", Sys.getenv("ANALYSIS_PYTHON","python"))
    status <- system2(py,c("-B","scripts/msm_lifetable.py"))
    stopifnot(status==0)
  }
  if("pool" %in% what) pool_all()
}
if (sys.nframe()==0L) main()
