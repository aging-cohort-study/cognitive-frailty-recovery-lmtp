# Run from the study root. The second source restores the primary learner screen.
data.table::setDTthreads(1L)
options(ranger.num.threads=1L)
stopifnot(all(Sys.getenv(c("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"))=="1"),
          all(Sys.getenv(c("TMPDIR","TEMP","TMP"))==Sys.getenv("TMPDIR")),
          normalizePath(dirname(tempdir()))==normalizePath(Sys.getenv("TMPDIR")))
source("scripts/route2_temporal_and_channels.R")
source("scripts/route2_final10_stats.R")
seeds <- 12345L + 0:9
output <- "results_age_and_ageing"
work <- file.path(output,"pw_work")
model_name <- "SA_person_wave_mi"
history_from <- c(soc_prev="soc",dig_prev="dig",state_prev="state_start")
fixed <- c("sex","edu")

# Use the primary draw for other sites. In HRS the overlapping observations of
# current and prior social activity are too sparse for correlation screening.
wave_rf <- function(z,co,seed) {
  if(co!="HRS") return(rf_draw(z,covs,seed))
  f <- setdiff(names(z),"age")
  z[f] <- lapply(z[f],factor)
  method <- ifelse(colSums(is.na(z))>0,"rf","")
  v <- names(method)[method!=""]
  stopifnot(all(v %in% covs))
  if(!length(v)) return(list(x=data.frame(),events=NULL))
  pred <- mice::make.predictorMatrix(z)
  pred[method=="",] <- 0L
  mi <- mice::mice(z,m=1L,maxit=5L,method=method,predictorMatrix=pred,
      remove.collinear=FALSE,seed=seed,rfPackage="ranger",ntree=10L,
      num.threads=1L,printFlag=FALSE)
  stopifnot(mi$iteration==5L,all(mi$method==method))
  x <- mice::complete(mi,1)[v]
  x[] <- lapply(x,function(y) as.numeric(as.character(y)))
  stopifnot(all(is.finite(as.matrix(x))))
  list(x=x,events=mi$loggedEvents)
}

# Indices always refer to the input order, including people with a skipped interval.
links <- function(d) {
  id <- d$person_id
  k <- d$episode_k
  stopifnot(!anyNA(id),!anyNA(k),!anyDuplicated(d[c("person_id","episode_k")]))
  ord <- order(k)
  first <- ord[match(id,id[ord])]
  prev <- match(paste(id,k-1L),paste(id,k))
  list(first=first,prev=prev)
}

draw_person_wave <- function(d,co,j) {
  ix <- links(d)
  events <- 0L
  for(k in sort(unique(d$episode_k))) {
    idx_k <- which(d$episode_k==k)
    if(k>1L) {
      for(v in fixed) {
        rows <- idx_k[ix$first[idx_k]!=idx_k]
        value <- d[[v]][ix$first[rows]]
        blank <- is.na(d[[v]][rows])
        stopifnot(!anyNA(value),all(d[[v]][rows[!blank]]==value[!blank]))
        d[[v]][rows[blank]] <- value[blank]
      }
      rows <- idx_k[!is.na(ix$prev[idx_k])]
      for(v in names(history_from)) {
        value <- d[[history_from[[v]]]][ix$prev[rows]]
        blank <- is.na(d[[v]][rows])
        stopifnot(!anyNA(value))
        if(co!="SHARE") stopifnot(all(d[[v]][rows[!blank]]==value[!blank]))
        # SHARE keeps each observed Wave 7 value or observed Wave 6 fallback.
        d[[v]][rows[blank]] <- value[blank]
      }
    }
    z <- d[idx_k,c(covs,"state_start",if(co=="SHARE") "country"),drop=FALSE]
    z$response <- ifelse(is.na(d$state_next[idx_k]),"unknown",paste0("state",d$state_next[idx_k]))
    ans <- wave_rf(z,co,seeds[j]+100L*k)
    events <- events+NROW(ans$events)
    for(v in names(ans$x)) d[[v]][idx_k] <- ans$x[[v]]
    stopifnot(!anyNA(d[idx_k,covs]))
  }
  d <- derive(d)
  stopifnot(!anyNA(d[covs]),all(d$soc %in% 0:1),all(d$dig %in% 0:1),
            all(d$dual_regime %in% 0:3))
  list(data=d,events=events)
}

# Compare to archived episodic draws, with the same person and wave masks.
# A pair with two discordant fields contributes only once to the union.
audit_draw <- function(raw,d,co,j) {
  ix <- links(raw)
  adj <- which(!is.na(ix$prev))
  rep_rows <- which(ix$first!=seq_len(nrow(raw)))
  eligible <- lapply(names(history_from),function(v)
    co!="SHARE" | is.na(raw[[v]][adj]))
  old <- readRDS(chain_path(co,j))
  stopifnot(identical(old$source_md5,unname(tools::md5sum(imp_file(co)))))
  prior <- raw
  prior[names(old$x)] <- old$x
  check <- function(x,prefix) {
    stopifnot(!anyNA(x[covs]))
    for(v in covs) {
      obs <- !is.na(raw[[v]])
      stopifnot(all(raw[[v]][obs]==x[[v]][obs]))
    }
    dif <- vapply(seq_along(history_from),function(i) {
      a <- x[[history_from[[i]]]][ix$prev[adj]]
      b <- x[[names(history_from)[i]]][adj]
      ok <- eligible[[i]]
      if(prefix=="post_") stopifnot(identical(as.numeric(a[ok]),as.numeric(b[ok])))
      ok & a!=b
    },logical(length(adj)))
    invariants <- vapply(fixed,function(v) sum(x[[v]][rep_rows]!=x[[v]][ix$first[rep_rows]]),numeric(1))
    counts <- c(colSums(dif),sum(rowSums(dif)>0L),invariants)
    if(prefix=="post_") stopifnot(all(counts==0L))
    as.data.frame(as.list(setNames(counts,paste0(prefix,c("soc","dig","state","any",fixed)))))
  }
  cbind(data.frame(site=co,imputation=j,seed=seeds[j],adjacent_pairs=length(adj),
      repeated_intervals=length(rep_rows),soc_pairs=sum(eligible[[1]]),
      dig_pairs=sum(eligible[[2]]),state_pairs=sum(eligible[[3]])),
      check(prior,"pre_"),check(d,"post_"))
}

refit <- function(raw,co,j) {
  mi <- draw_person_wave(raw,co,j)
  d <- define_y(mi$data)
  audit <- audit_draw(raw,d,co,j)
  rownames(d) <- NULL
  fold <- stage_folds(d$person_id,seeds[j])
  stopifnot(identical(sort(unique(fold)),1:5),
            !anyDuplicated(unique(data.frame(id=d$person_id,fold))$id),
            all(!is.na(d$alive_robust)==(d$cens==1)),
            all(!is.na(d$alive_domain_reduced)==(d$cens==1)),
            all(d$alive_domain_reduced>=d$alive_robust,na.rm=TRUE))
  x <- adjustment(d)
  fits <- lapply(c(TRUE,FALSE),function(shifted) temporal_arm(d,x,d$dual_score,j,shifted))
  rows <- bind(lapply(outcomes,function(ep) {
    z <- lapply(fits,function(b) {
      p <- b[[ep]]
      target(d[[ep]],p$q,p$qd,p$w,update=FALSE)
    })
    est <- pair_rows(context(d,co,j,ep,model_name),"dual_step",z[[1]],z[[2]],d$person_id)
    u <- cbind(z[[1]]$phi,z[[2]]$phi)
    ss <- crossprod(rowsum(sweep(u,2L,colMeans(u)),d$person_id,reorder=FALSE))
    data.frame(est[est$metric=="rd",],seed=seeds[j],shift=z[[1]]$value,reference=z[[2]]$value,
      sum_ss=ss[1,1],sum_rr=ss[2,2],sum_sr=ss[1,2],mi_events=mi$events)
  }))
  list(rows=rows,fold=fold,pred=fits,completed=d[covs],audit=audit)
}

# Recover the two targeted means and the clustered SE from held-out scores.
check_refit <- function(b,raw,co,j) {
  d <- define_y(raw)
  d[covs] <- b$completed
  stopifnot(identical(b$audit,audit_draw(raw,d,co,j)),
            identical(b$fold,stage_folds(d$person_id,seeds[j])),
            identical(sort(unique(b$fold)),1:5),
            all(b$rows$site==co),all(b$rows$analysis==model_name),
            all(b$rows$imputation==j),all(b$rows$seed==seeds[j]))
  b$rows$score_max_error <- NA_real_
  for(ep in outcomes) {
    y <- d[[ep]]
    idx <- which(b$rows$endpoint==ep)
    row <- b$rows[idx,]
    scores <- lapply(b$pred,function(v) {
      p <- v[[ep]]
      stopifnot(all(p$diag$target_converged),all(p$diag$person_overlap==0L),
                all(is.finite(c(p$q,p$qd,p$w))),all(p$w[is.na(y)]==0),
                all(p$diag$events==sum(y,na.rm=TRUE)),all(p$diag$observed==sum(d$cens)))
      p$qd+p$w*ifelse(d$cens==1,y-p$q,0)
    })
    difference <- scores[[1]]-scores[[2]]
    sums <- rowsum(difference-mean(difference),d$person_id,reorder=FALSE)
    err <- max(abs(row$se-sd(drop(sums))*sqrt(nrow(sums))/length(y)),
               abs(row$estimate-mean(b$pred[[1]][[ep]]$qd-b$pred[[2]][[ep]]$qd)),
               abs(row$shift-mean(b$pred[[1]][[ep]]$qd)),
               abs(row$reference-mean(b$pred[[2]][[ep]]$qd)))
    stopifnot(nrow(row)==1L,nrow(sums)==row$persons,row$n==length(y),err<1e-10)
    b$rows$score_max_error[idx] <- err
  }
  list(rows=b$rows,audit=b$audit)
}

one_job <- function(job) {
  co <- job$cohort
  j <- job$j
  path <- file.path(work,sprintf("%s_%02d.rds",co,j))
  src <- c(imp_file(co),chain_path(co,j),file.path("scripts",c("aa_person_wave_mi.R",
      "route2_temporal_and_channels.R","route2_final10_stats.R","route2_domain_reduction.R",
      "stage1_estimates.R","stage1_tmle.R","stage1_joint.R","stage1_impute.R","stage1_pool.R")))
  signature <- tools::md5sum(src)
  stopifnot(!anyNA(signature))
  raw <- read_stage(imp_file(co))
  b <- if(file.exists(path)) readRDS(path)
  if(!identical(b$signature,signature)) {
    message("Starting ",co," ",j)
    warnings <- character()
    b <- withCallingHandlers(refit(raw,co,j),warning=function(w) {
      warnings <<- c(warnings,conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    b$warnings <- table(warnings)
    b$signature <- signature
    saveRDS(b,path,compress="gzip")
    b <- readRDS(path)
  }
  result <- check_refit(b,raw,co,j)
  message("Verified ",co," ",j," warnings ",sum(b$warnings))
  result
}

run_jobs_pw <- function(workers=8L) {
  stopifnot(workers>=1L,workers<=8L)
  jobs <- expand.grid(cohort=c("SHARE","HRS","MHAS","CHARLS","ELSA"),j=seq_along(seeds),
                      stringsAsFactors=FALSE)
  jobs <- jobs[order(match(jobs$cohort,unique(jobs$cohort)),jobs$j),]
  cl <- parallel::makeCluster(workers,outfile=file.path(work,"refit.log"),rscript_args="--vanilla")
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl,{
    source("scripts/aa_person_wave_mi.R")
    setup_stage()
    stopifnot(data.table::getDTthreads()==1L,getOption("ranger.num.threads")==1L)
    NULL
  })
  parallel::parLapplyLB(cl,split(jobs,seq_len(nrow(jobs))),function(job) {
    tryCatch(one_job(job),error=function(e) {
      message("Error ",job$cohort," ",job$j," ",conditionMessage(e))
      stop(e)
    })
  },chunk.size=1L)
}

write_pw <- function(z,name) {
  stopifnot(!anyNA(z))
  for(v in names(z)) if(is.double(z[[v]])) z[[v]] <- sprintf("%.17g",z[[v]])
  data.table::fwrite(z,file.path(output,paste0("aa_pw_mi_",name,".csv")),nThread=1L)
}

summarize_pw <- function(results) {
  est <- bind(lapply(results,"[[","rows"))
  audit <- bind(lapply(results,"[[","audit"))
  stopifnot(nrow(est)==100L,nrow(audit)==50L,all(est$folds==5L),all(est$split_persons==0L),
            all(est$score_max_error<1e-10),all(est$se>0),all(est$metric=="rd"),
            all(audit[startsWith(names(audit),"post_")]==0L))
  for(j in seq_along(seeds)) {
    u <- audit[audit$imputation==j,]
    stopifnot(setequal(u$site,cohorts),sum(u$adjacent_pairs[u$site!="SHARE"])==12275L,
              u$adjacent_pairs[u$site=="SHARE"]==3250L,u$soc_pairs[u$site=="SHARE"]==27L,
              sum(u$repeated_intervals)==16190L)
  }
  key <- c("analysis","endpoint","site","contrast","metric")
  counts <- c("n","persons","observed","events")
  tab <- by_key(est,key,function(z) {
    stopifnot(nrow(unique(z[counts]))==1L)
    cbind(z[1,c(key,counts)],stage1_rubin(z))
  })
  # Use archived cohort estimates for both comparator populations.
  comparator <- function(file,label) {
    x <- read_stage(file.path("results_route2",file))
    x[x$analysis==label & x$contrast=="dual_step" & x$metric=="rd" & x$endpoint %in% outcomes,]
  }
  episodic <- comparator("route2_lmtp_cohort.csv","primary")
  isolated <- comparator("route2_rev2_cohort.csv","SA_fold_mi")
  meta <- bind(lapply(outcomes,function(ep) {
    z <- tab[tab$endpoint==ep,]
    stopifnot(setequal(z$site,cohorts),sum(z$n)==56617L,sum(z$persons)==40427L,
              sum(z$observed)==41306L)
    bind(lapply(c("All","ELSA"),function(omit) {
      compare <- function(x) {
        y <- x[x$endpoint==ep,]
        stopifnot(setequal(y$site,cohorts),all(y$n==z$n[match(y$site,z$site)]))
        subset_summary(y,model_name,omit)$estimate
      }
      cbind(subset_summary(z,model_name,omit),
            episodic_rd=compare(episodic),fold_isolated_rd=compare(isolated))
    }))
  }))
  stopifnot(nrow(tab)==10L,nrow(meta)==4L,all(meta$hk_multiplier>=1))
  write_pw(est,"imputations")
  write_pw(tab,"cohort")
  write_pw(meta,"meta")
  write_pw(audit,"consistency_audit")
  print(meta[c("endpoint","k","estimate","lower","upper","hk_lower","hk_upper",
               "episodic_rd","fold_isolated_rd")],digits=12,row.names=FALSE)
  print(aggregate(cbind(pre_soc,pre_dig,pre_state,pre_any,post_any)~site,audit,sum))
}

if(sys.nframe()==0L) {
  dir.create(work,recursive=TRUE,showWarnings=FALSE)
  results <- run_jobs_pw(workers=min(8L,as.integer(Sys.getenv("STAGE1_WORKERS","8"))))
  summarize_pw(results)
}
