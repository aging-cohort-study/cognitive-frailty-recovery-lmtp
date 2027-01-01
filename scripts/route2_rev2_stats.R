data.table::setDTthreads(1L)
# Run after route2_rev2_checks.py and the primary analysis, from the study root.
source("scripts/route2_temporal_and_channels.R")
source("scripts/route2_final10_stats.R") # restores primary screening and supplies reml_hk
seeds <- 0x0135296AL + 0:9
revwork <- file.path(output,"rev2_work")
dir.create(revwork,recursive=TRUE,showWarnings=FALSE)
panels <- list(SA_age65_refit=cohorts, SA_fold_mi=cohorts,
               SA_share_w8_window="SHARE", SA_neg_income=c("CHARLS","MHAS","ELSA"),
               SA_unassigned_fail=cohorts, SA_unassigned_all_fail="HRS")
panel_path <- function(a,co) if(a %in% c("SA_fold_mi","SA_age65_refit")) imp_file(co) else
  file.path(revwork,paste0(a,"_",co,".csv"))
draw_panel <- function(d,co,j,blind) {
  fold <- stage_folds(d$person_id,seeds[j])
  inputs <- c(covs,"episode_k","state_start",if(co=="SHARE") "country")
  z <- d[inputs]
  if(!blind) z$response <- ifelse(is.na(d$state_next),"unknown",paste0("state",d$state_next))
  groups <- if(blind) split(seq_len(nrow(d)),fold) else list(seq_len(nrow(d)))
  if(blind) stopifnot(length(groups)==5L,identical(names(z),inputs),
      !anyDuplicated(unique(data.frame(id=d$person_id,fold))$id))
  events <- 0L
  for(i in groups) {
    # rf_draw factors each column anew within this subset and decodes
    # levels by their labels. Separate calls share neither records nor fits.
    sub <- droplevels(z[i,,drop=FALSE])
    if(blind) stopifnot(length(unique(fold[i]))==1L,
         !length(intersect(d$person_id[i],d$person_id[-i])))
    ans <- rf_draw(sub,covs,seeds[j])
    events <- events+NROW(ans$events)
    for(v in names(ans$x)) d[[v]][i] <- ans$x[[v]]
  }
  stopifnot(!anyNA(d[covs]),all(d$soc %in% 0:1),all(d$dig %in% 0:1))
  list(data=derive(d),fold=fold,events=events)
}
one_refit <- function(job) {
  co <- job$cohort; j <- job$j; a <- job$analysis
  f <- panel_path(a,co)
  dest <- file.path(revwork,sprintf("%s_%s_%02d.rds",a,co,j))
  signature <- unname(tools::md5sum(c(f,if(a=="SA_age65_refit" || startsWith(a,"SA_unassigned")) chain_path(co,j))))
  stopifnot(!anyNA(signature))
  if(file.exists(dest)) {
    saved <- readRDS(dest)
    if(identical(saved$signature,signature)) return(saved$rows)
  }
  d <- read_stage(f)
  events <- 0L
  if(a=="SA_age65_refit" || startsWith(a,"SA_unassigned")) {
    # State remains unassigned for the auxiliary predictor in both
    # non-recovery scenarios. Reuse the original ten completed covariate draws.
    src <- load_imp(co,j)
    stopifnot(identical(d$person_id,src$person_id),all(d$episode_k==src$episode_k))
    if(a=="SA_age65_refit") d <- define_y(src[src$age>=65,]) else {
      stopifnot(all(is.na(src$state_next)==is.na(d$state_next)))
      d[c(covs,"dual_score","dual_regime")] <- src[c(covs,"dual_score","dual_regime")]
    }
    fold <- stage_folds(d$person_id,seeds[j])
  } else {
    mi <- draw_panel(d,co,j,a=="SA_fold_mi")
    d <- define_y(mi$data)
    fold <- mi$fold
    events <- mi$events
  }
  rownames(d) <- NULL
  stopifnot(identical(fold,stage_folds(d$person_id,seeds[j])),
            all(!is.na(d$alive_robust)==(d$cens==1)),
            all(!is.na(d$alive_domain_reduced)==(d$cens==1)),
            all(d$alive_domain_reduced>=d$alive_robust,na.rm=TRUE))
  x <- adjustment(d)
  # temporal_arm checks each training/validation index against stage_folds,
  # including person disjointness, for each endpoint and both policy arms.
  fits <- lapply(c(TRUE,FALSE),function(shifted) temporal_arm(d,x,d$dual_score,j,shifted))
  rows <- bind(lapply(outcomes,function(ep) {
    z <- lapply(fits,function(b) {
      p <- b[[ep]]
      target(d[[ep]],p$q,p$qd,p$w,update=FALSE)
    })
    est <- pair_rows(context(d,co,j,ep,a),"dual_step",z[[1]],z[[2]],d$person_id)
    u <- cbind(z[[1]]$phi,z[[2]]$phi)
    sums <- rowsum(sweep(u,2L,colMeans(u)),d$person_id,reorder=FALSE)
    ss <- crossprod(sums)
    data.frame(est[est$metric=="rd",],shift=z[[1]]$value,reference=z[[2]]$value,
               sum_ss=ss[1,1],sum_rr=ss[2,2],sum_sr=ss[1,2],min_age=min(d$age),
               mi_groups=if(a=="SA_fold_mi") 5L else 1L,mi_events=events)
  }))
  saveRDS(list(signature=signature,rows=rows,fold=fold,pred=fits),dest,compress=FALSE)
  message(Sys.time()," Done ",a," ",co," ",j)
  rows
}
rev_jobs <- function(keys) {
  grid <- bind(lapply(keys,function(a) expand.grid(analysis=a,cohort=panels[[a]],j=1:10,
                                                 stringsAsFactors=FALSE)))
  grid <- grid[order(match(grid$cohort,c("SHARE","HRS","MHAS","CHARLS","ELSA")),grid$j),]
  split(grid,seq_len(nrow(grid)))
}
# Reconstruct the paired estimates from the held-out predictions before
# accepting any worker cache. A mismatch invalidates the entire refit.
check_refit <- function(job) {
  a <- job$analysis; co <- job$cohort; j <- job$j
  f <- panel_path(a,co)
  b <- readRDS(file.path(revwork,sprintf("%s_%s_%02d.rds",a,co,j)))
  d <- read_stage(f)
  if(a=="SA_age65_refit") d <- d[d$age>=65,]
  if(!startsWith(a,"SA_unassigned")) d <- define_y(d)
  if(a=="SA_unassigned_fail" && co!="HRS") {
    both <- tools::md5sum(c(f,panel_path("SA_unassigned_all_fail",co)))
    stopifnot(both[1]==both[2])
  }
  stopifnot(identical(b$fold,stage_folds(d$person_id,seeds[j])),
            identical(sort(unique(b$fold)),1:5),
            all(b$rows$site==co),all(b$rows$analysis==a),all(b$rows$imputation==j))
  for(ep in outcomes) {
    y <- d[[ep]]
    row <- b$rows[b$rows$endpoint==ep,]
    scores <- lapply(b$pred,function(v) {
      p <- v[[ep]]
      stopifnot(all(p$diag$target_converged),all(p$diag$person_overlap==0L),
                all(is.finite(c(p$q,p$qd,p$w))),all(p$w[is.na(y)]==0),
                all(p$diag$events==sum(y,na.rm=TRUE)),all(p$diag$observed==sum(d$cens)))
      p$qd + p$w * ifelse(d$cens==1,y-p$q,0)
    })
    difference <- scores[[1]]-scores[[2]]
    sums <- rowsum(difference-mean(difference),d$person_id,reorder=FALSE)
    stopifnot(nrow(row)==1L,nrow(sums)==row$persons,row$n==length(y),
              abs(row$se-sd(drop(sums))*sqrt(nrow(sums))/length(y))<1e-10,
              abs(row$estimate-mean(b$pred[[1]][[ep]]$qd-b$pred[[2]][[ep]]$qd))<1e-10)
  }
  TRUE
}
run_rev <- function(keys) {
  cl <- parallel::makeCluster(min(8L,as.integer(Sys.getenv("STAGE1_WORKERS","8"))),outfile=file.path(revwork,"refits.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{source("scripts/route2_rev2_stats.R");setup_stage()})
  z <- parallel::parLapplyLB(cl,rev_jobs(keys),function(job) {
    tryCatch(withCallingHandlers(one_refit(job),warning=function(w) {
        message(job$analysis," ",job$cohort," ",job$j,": ",conditionMessage(w))
        invokeRestart("muffleWarning")
    }),error=function(e) {
      msg <- paste("ERROR",job$analysis,job$cohort,job$j,conditionMessage(e))
      message(msg)
      msg
    })
  },chunk.size=1L)
  bad <- vapply(z,is.character,logical(1))
  if(any(bad)) stop(paste(unique(unlist(z[bad])),collapse="\n"))
  bind(z)
}
summarize_rev <- function(est) {
  stopifnot(nrow(est)==400L,!anyNA(est),all(est$folds==5L),all(est$split_persons==0L))
  old <- subset(read2("lmtp_imputations"),analysis=="primary" & contrast=="dual_step" &
                endpoint %in% outcomes & metric=="rd")
  rows <- list()
  for(a in names(panels)) for(co in cohorts) for(ep in outcomes) {
    # The two failure definitions are identical outside HRS. Other unchanged
    # cohorts contribute the original paired estimates in the restricted fits.
    src <- if(co %in% panels[[a]]) a else if(a=="SA_unassigned_all_fail")
            "SA_unassigned_fail" else "primary"
    z <- subset(if(src=="primary") old else est,site==co & endpoint==ep & analysis==src)
    counts <- unique(z[c("n","persons","observed","events")])
    stopifnot(nrow(counts)==1L)
    rows[[length(rows)+1L]] <- cbind(data.frame(analysis=a,endpoint=ep,site=co,
           contrast="dual_step",metric="rd",source_analysis=src),stage1_rubin(z),counts)
  }
  wald <- function(z) transform(z,wald_lower=estimate-qnorm(.975)*se,wald_upper=estimate+qnorm(.975)*se)
  cohort <- wald(bind(rows))
  rows <- list()
  add <- function(...) rows[[length(rows)+1L]] <<- subset_summary(...)
  for(ep in outcomes) for(a in names(panels)) {
    z <- subset(cohort,endpoint==ep & analysis==a)
    stopifnot(nrow(z)==5L)
    add(z,a)
    if(a=="SA_age65_refit") {
      stopifnot(sum(z$n)==43790)
      add(z,"SA_age65_no_elsa","ELSA")
      add(subset(z,site=="HRS"),"HRS_age65_refit")
    } else {
      stopifnot(sum(z$n)==56617L,sum(z$observed)==41306L+
        switch(a,SA_share_w8_window=-862L,SA_unassigned_fail=4879L,SA_unassigned_all_fail=5771L,0L))
    }
  }
  meta <- wald(as.data.frame(data.table::rbindlist(rows,use.names=TRUE,fill=TRUE)))
  stopifnot(nrow(meta)==16L,all(meta$hk_multiplier[meta$k>1]>=1))
  write_table(est,"rev2_imputations")
  write_table(cohort,"rev2_cohort")
  write_table(meta,"rev2_meta")
  print(meta[c("analysis","endpoint","n","observed","estimate","lower","upper","hk_lower","hk_upper")],
        digits=6,row.names=FALSE)
}
if(sys.nframe()==0L) {
  keys <- commandArgs(trailingOnly=TRUE)
  if(!length(keys)) keys <- names(panels)
  stopifnot(all(keys %in% names(panels)))
  est <- run_rev(keys)
  stopifnot(all(vapply(rev_jobs(keys),check_refit,logical(1))))
  if(setequal(keys,names(panels))) summarize_rev(est)
}
