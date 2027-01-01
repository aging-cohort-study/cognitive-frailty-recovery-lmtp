data.table::setDTthreads(1L)
# Independent chains. An observed response code is an auxiliary predictor only.
cohorts <- c("HRS","SHARE","CHARLS","ELSA","MHAS")
seeds <- 0x0135296AL + 0:9
conf <- c("sex","edu","age","marital","income_q","emp","smoke","drink","pa","bmi_cat","ncd","lonely")
history_cols <- c("soc_prev","dig_prev","state_prev")
covs <- c(conf, "soc","dig", history_cols)
cache <- "internal/stage1"
read_stage <- function(f) {
  data.table::setDTthreads(1L)
  fields <- names(data.table::fread(f,nrows=0,integer64="character"))
  data.table::fread(f, na.strings=c("","NA"), data.table=FALSE,
    colClasses=list(character=intersect(fields,c("person_uid","person_id","country"))))
}
imp_file <- function(co) paste0("data_clean/",co,"_impaired_episodes.csv")
imp_rds <- function(co) paste0("data_clean/",co,"_impaired_mi10.rds")
chain_path <- function(co,j) file.path(cache,sprintf("%s_mi%02d.rds",co,j))
derive <- function(x) {
  x$dual_score <- x$soc + x$dig
  x$dual_regime <- x$soc + 2*x$dig
  x
}
rf_draw <- function(z, vars, seed) {
  f <- setdiff(names(z),"age")
  z[f] <- lapply(z[f],factor)
  method <- ifelse(colSums(is.na(z)) > 0, "rf","")
  stopifnot(all(names(method)[method!=""] %in% vars))
  pred <- mice::make.predictorMatrix(z)
  pred[method == "",] <- 0L
  if (all(method == "")) return(list(x=data.frame(),events=NULL,means=NULL))
  # The very few joint observations of HRS social histories cause mice's
  # pairwise correlation filter to discard the entire soc_prev target.
  mi <- mice::mice(z, m=1L, maxit=5L, method=method, predictorMatrix=pred,
                   remove.collinear=!("soc_prev" %in% names(z) && any(z$episode_k==4L)),
                   seed=seed, rfPackage="ranger", ntree=10L, num.threads=1L, printFlag=FALSE)
  stopifnot(mi$iteration==5L, all(mi$method==method))
  v <- names(method)[method!=""]
  completed <- mice::complete(mi,1)[v]
  for (a in v) {
    o <- !is.na(z[[a]])
    stopifnot(all(completed[[a]][o]==z[[a]][o]),!anyNA(completed[[a]]))
    completed[[a]] <- as.numeric(as.character(completed[[a]]))
    stopifnot(all(is.finite(completed[[a]])))
  }
  list(x=completed,events=mi$loggedEvents,means=mi$chainMean)
}
impute_one <- function(job) {
  co <- job$cohort
  j <- job$imputation
  f <- imp_file(co)
  d <- read_stage(f)
  z <- d[c(covs,"episode_k","state_start",if(co=="SHARE") "country")]
  z$response <- ifelse(is.na(d$state_next),"unknown",paste0("state",d$state_next))
  ans <- rf_draw(z,covs,seeds[j])
  ans$seed <- seeds[j]
  ans$source_md5 <- unname(tools::md5sum(f))
  saveRDS(ans,chain_path(co,j))
  message(Sys.time()," MI ",co," ",j)
  NULL
}
assemble_mi <- function(co) {
  f <- imp_file(co)
  d <- read_stage(f)
  h <- unname(tools::md5sum(f))
  a <- lapply(seq_along(seeds),function(j) readRDS(chain_path(co,j)))
  data <- lapply(seq_along(a),function(j) {
    z <- a[[j]]
    stopifnot(identical(seeds[j],z$seed),identical(h,z$source_md5))
    x <- d
    x[names(z$x)] <- z$x
    x <- derive(x)
    stopifnot(!anyNA(x[covs]),identical(d$state_next,x$state_next),
      identical(d$alive_improved,x$alive_improved),identical(d$alive_robust,x$alive_robust),
      identical(d$survivor_improved,x$survivor_improved),all(x$dual_regime %in% 0:3))
    x
  })
  out <- list(data=data,seeds=seeds,source_md5=h,maxit=5L,method="rf",rfPackage="ranger",
              events=lapply(a,"[[","events"),means=lapply(a,"[[","means"))
  saveRDS(out,imp_rds(co))
  log <- do.call(rbind,lapply(seq_along(a),function(j) {
    v <- a[[j]]$events
    data.frame(cohort=co,imputation=j,seed=sprintf("0x%08x",seeds[j]),mice_events=NROW(v),
      targets=paste(names(a[[j]]$x),collapse=" "),complete=nrow(data[[j]]),maxit=5L)
  }))
  log
}
panel_draw <- function(co) {
  d <- read_stage("data_clean/ALL5_baseline_observed.csv")
  d <- d[d$cohort==co,]
  v <- c("sex","edu","soc","dig")
  # Supplement the impaired episodic MI for robust entrants and MSM panels.
  z <- d[c(v,"age","state_start",if(co=="SHARE") "country")]
  a <- rf_draw(z,v,seeds[1L])
  d[names(a$x)] <- a$x
  stopifnot(!anyNA(d[v]))
  saveRDS(d[c("person_uid",v)],file.path(cache,paste0(co,"_panel_draw.rds")))
  message(Sys.time()," panel ",co)
  NULL
}
run_mi <- function(workers=8L) {
  cl <- parallel::makeCluster(workers,outfile=file.path(cache,"imputation.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/stage1_impute.R");NULL})
  jobs <- expand.grid(cohort=c("SHARE","HRS","MHAS","CHARLS","ELSA"),imputation=1:10,
                      stringsAsFactors=FALSE)
  jobs <- split(jobs,seq_len(nrow(jobs)))
  parallel::parLapplyLB(cl,c(as.list(cohorts),jobs),function(job) {
    if (is.character(job)) panel_draw(job) else impute_one(job)
  },chunk.size=1)
  logs <- do.call(rbind,lapply(cohorts,assemble_mi))
  write.csv(logs,"results/stage1_imputation_diagnostics.csv",row.names=FALSE)
}

make_uploads <- function() {
  put <- function(x,f) data.table::fwrite(x,file.path("data_clean",f),na="",nThread=1)
  bl <- read_stage("data_clean/ALL5_baseline_observed.csv")
  first <- do.call(rbind,lapply(cohorts,function(co) {
    d <- read_stage(imp_file(co))
    mi <- readRDS(chain_path(co,1L))
    stopifnot(mi$seed==seeds[1],mi$source_md5==unname(tools::md5sum(imp_file(co))))
    d[names(mi$x)] <- mi$x
    d[d$episode_k==1,c("person_uid",covs)]
  }))
  panel <- do.call(rbind,lapply(cohorts,function(co) readRDS(file.path(cache,paste0(co,"_panel_draw.rds")))))
  b <- bl[c("person_uid","cohort","country","age","state_start","sex","edu","soc","dig")]
  v <- c("sex","edu","soc","dig")
  b[v] <- panel[match(b$person_uid,panel$person_uid),v]
  impaired <- bl$state_start>0
  i <- match(b$person_uid[impaired],first$person_uid)
  stopifnot(!anyNA(i),!anyDuplicated(i),length(i)==nrow(first))
  b[impaired,v] <- first[i,v]
  b <- derive(b)
  stopifnot(!anyNA(b))
  put(b,"ALL5_baseline_completed.csv")
  u <- bl[impaired,]
  u[covs] <- first[i,covs]
  u <- derive(u)
  upload <- data.frame(cohort=u$cohort,country=u$country,person_uid=u$person_uid,
    baseline_state=c("1_Physical_frailty","2_Cognitive_impairment","3_Cognitive_frailty")[u$state_start],
    pre_state=u$state_prev,soc_t1=u$soc,dig_t1=u$dig,dual_score_t1=u$dual_score,
    dual_regime_t1=c("0_Neither","1_Social_only","2_Digital_only","3_Both_engaged")[1+u$dual_regime],
    soc_t0=u$soc_prev,dig_t0=u$dig_prev,age=u$age,sex=c("Male","Female")[1+u$sex],
    edu=c("Below_upper_secondary","Upper_secondary","Tertiary")[u$edu],
    marital=c("Unpartnered","Partnered")[1+u$marital],income_q=paste0("Q",u$income_q),
    emp=c("Not_working","Working","Retired")[u$emp],smoke=c("Never","Former","Current")[u$smoke],
    drink=u$drink,pa=u$pa,bmi_cat=c("Normal_under","Overweight","Obese")[u$bmi_cat],
    ncd=u$ncd,lonely=u$lonely)
  stopifnot(!anyNA(upload))
  endpoints <- c("ever_alive_improved","ever_reverted_robust","first_alive_improved","died_followup")
  put(cbind(upload,u[endpoints]),"ALL5_impaired_baseline_upload.csv")
  for (n in 4:5) {
    name <- paste0("ALL",9-n,"_msm_panel_",n,"state")
    p <- read_stage(paste0("data_clean/",name,"_observed.csv"))
    cols <- c("sex_num","edu_num","soc_base","dig_base","dual_score_base","dual_regime_base")
    p[cols] <- b[match(p$person_uid,b$person_uid),c(v,"dual_score","dual_regime")]
    stopifnot(!anyNA(p[cols]))
    put(p,paste0(name,".csv"))
  }
  # Proportional allocations with exact total via largest remainders.
  people <- p[p$time_years==0,]
  strata <- interaction(people$cohort,people$state,people$sex_num,
                cut(people$age_base,c(0,65,75,Inf),right=FALSE),drop=TRUE)
  groups <- split(people$person_uid,strata)
  size <- min(15000L,nrow(people))
  quotas <- lengths(groups)*size/nrow(people)
  take <- floor(quotas)
  extra <- head(order(quotas-take,decreasing=TRUE),size-sum(take))
  take[extra] <- take[extra]+1
  set.seed(seeds[1])
  selection <- unlist(Map(function(ids,k) sample(ids,k),groups,take),use.names=FALSE)
  stopifnot(length(selection)==size,!anyDuplicated(selection))
  small <- p[p$person_uid %in% selection,c("person_uid","cohort","time_years","state","age_base",cols)]
  stopifnot(!anyNA(small))
  put(small,"subsample_msm_5state_input.csv")
  write.csv(data.frame(stratum=names(groups),n=lengths(groups),selected=take),
            "results/stage1_upload_sampling.csv",row.names=FALSE)
  stopifnot(all(file.size(file.path("data_clean",c("subsample_msm_5state_input.csv",
                      "ALL5_impaired_baseline_upload.csv"))) < 3e7))
}
