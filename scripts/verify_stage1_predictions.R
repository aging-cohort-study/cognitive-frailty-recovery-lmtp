data.table::setDTthreads(1L)
# Independent audit of Stage 1 saved predictions. No estimation code is sourced.
# Recompute individual-disjoint folds, effects and clustering with a separate
# Newton logistic update and covariance delta method on paired arm risks.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
root <- "internal/stage1"
labels <- c("soc_ipsi","dig_ipsi","dual_step","natural","dual_natural")
names4 <- c("00","10","01","11")
metric <- c("theta_shift","theta_ref","rd","log_rr")
ids <- c("analysis","endpoint","site","contrast","metric","imputation")

fold_check <- function(code, d, index) {
  pid <- unique(d$person_id)
  set.seed((0x0135296AL + 0:9)[index])
  u <- sample.int(length(pid))
  by_person <- (order(u)-1L) %% 5L + 1L
  stopifnot(identical(code, by_person[match(d$person_id,pid)]),
            length(unique(code))==5L)
}

cluster_cov <- function(ic,person) {
  z <- as.matrix(ic)
  s <- rowsum(z,person,reorder=FALSE)
  n <- tabulate(match(person,unique(person)),nbins=nrow(s))
  adjusted <- s - n %o% colMeans(z)
  cov(adjusted)*nrow(s)/nrow(z)^2
}

update_score <- function(y,x,z,w,refit) {
  stopifnot(all(w[is.na(y)]==0),all(is.finite(c(x,z,w))),all(w>=0),sum(w)>0)
  ok <- w>0
  if (refit) {
    # Newton with a bracket for near-separation. The estimated intercept sets
    # the weighted mean predicted response to the weighted empirical fraction.
    eta <- qlogis(pmin(pmax(x,1e-5),1-1e-5))
    p <- w[ok]/sum(w[ok])
    observed <- sum(p*y[ok])
    stopifnot(observed>0,observed<1)
    eps <- 0
    lo <- -65
    hi <- 65
    for (k in 1:80) {
      fitted <- plogis(eta[ok]+eps)
      dif <- sum(p*fitted)-observed
      if (abs(dif)<5e-15) break
      if (dif>0) hi <- eps else lo <- eps
      eps <- eps - dif/sum(p*fitted*(1-fitted))
      if (!is.finite(eps) || eps<=lo || eps>=hi) eps <- (lo+hi)/2
    }
    stopifnot(abs(dif)<1e-11)
    x <- plogis(eta + eps)
    z <- plogis(qlogis(pmin(pmax(z,1e-5),1-1e-5))+eps)
  }
  ic <- z
  ic[ok] <- ic[ok]+w[ok]*(y[ok]-x[ok])
  list(mu=mean(z),ic=ic)
}

pairs <- function(point,covariance,a,b,contrast) {
  # Delta method on the full covariance, including every off-diagonal term.
  s <- point[a]
  r <- point[b]
  jac <- cbind(c(1,0,1,1/s),c(0,1,-1,-1/r))
  mat <- covariance[c(a,b),c(a,b)]
  data.frame(contrast,metric,estimate=c(s,r,s-r,log(s)-log(r)),
             se=sqrt(diag(jac%*%mat%*%t(jac))))
}

joint_results <- function(co,j,d) {
  z <- readRDS(file.path(root,"joint",paste0(co,"_",j,".rds")))
  stopifnot(identical(z$person_uid,d$person_uid),identical(z$episode_k,d$episode_k),
            max(abs(rowSums(z$joint)-1))<1e-10,all(z$joint>=0),all(z$obs>=0 & z$obs<=1))
  fold_check(z$fold,d,j)
  arm <- d$dual_regime+1
  rows <- seq_len(nrow(d))
  p <- pmax(z$obs,.01)
  all_pairs <- all_cov <- list()
  for (ep in c("alive_improved","alive_robust")) {
    y <- d[[ep]]
    Q <- z[[ep]]
    m <- Q[cbind(rows,arm)]
    a <- lapply(1:4,function(k) {
      w <- as.numeric(arm==k & !is.na(y))/(pmax(.001,z$joint[,k])*p)
      update_score(y,m,Q[,k],w,TRUE)
    })
    V <- cluster_cov(do.call(cbind,lapply(a,"[[","ic")),d$person_id)
    mu <- vapply(a,"[[",numeric(1),"mu")
    all_cov[[ep]] <- data.frame(site=co,endpoint=ep,imputation=j,
      as.list(setNames(as.vector(V),as.vector(outer(names4,names4,function(a,b)paste0("cov",a,"_",b))))))
    out <- lapply(2:4,function(k)pairs(mu,V,k,1,paste0("joint",names4[k])))
    for (exposure in c("soc","dig")) {
      # Enumerate each observed co-exposure pair and derive its conditional
      # response means and probability from the four-category joint law.
      step <- if (exposure=="soc") 1 else 2
      A <- d[[exposure]]
      off <- cbind(rows,arm-step*A)
      on <- cbind(rows,arm+step*(1-A))
      chance <- z$joint[on]/(z$joint[on]+z$joint[off])
      diff <- Q[on] - Q[off]
      base <- m
      base[!is.na(y)] <- m[!is.na(y)]+(y[!is.na(y)]-m[!is.na(y)])/p[!is.na(y)]
      for (delta in c(1.25,1.5,2,3)) {
        normalizer <- (1-chance)+delta*chance
        # Algebraic equivalent of the one-step score expressed as a difference
        # from the natural course. No inverse propensity factors are needed.
        weight <- delta^A / normalizer
        alt <- Q[off]+diff*(delta*chance/normalizer)+weight*(base-m)+
          delta*(A-chance)*diff/normalizer^2
        vv <- cluster_cov(cbind(alt,base),d$person_id)
        name <- paste0(exposure,"_odds",as.integer(100*delta))
        out[[name]] <- pairs(c(mean(alt),mean(base)),vv,1,2,name)
      }
    }
    all_pairs[[ep]] <- data.frame(site=co,analysis="primary",imputation=j,endpoint=ep,rbindlist(out))
  }
  list(est=rbindlist(all_pairs),cov=rbindlist(all_cov))
}

policy_results <- function(co,j,d,site,mode) {
  if(mode=="country") d <- d[d$country==site,]
  z <- lapply(labels,function(arm) {
    path <- file.path(root,"tmle",paste0(paste(site,mode,j,arm,sep="_"),".rds"))
    f <- readRDS(path)
    stopifnot(identical(f$id,d$person_uid),identical(f$wave,d$episode_k),
              identical(as.character(f$job$arm),arm),f$job$imputation==j,
              all(sapply(f$pred,function(s) all(s$diag$target_converged))))
    fold_check(f$fold,d,j)
    if(mode=="SA4") stopifnot(!any(grepl("^(soc_prev|dig_prev|state_prev)",f$vars)))
    f$pred
  })
  groups <- list(rep(TRUE,nrow(d)))
  names(groups) <- mode
  if(mode=="primary") groups <- c(groups,list(state1=d$state_start==1,state2=d$state_start==2,
      state3=d$state_start==3,age50_64=d$age<65,age65_74=d$age>=65&d$age<75,age75plus=d$age>=75,
      male=d$sex==0,female=d$sex==1,SA1=d$episode_k==1,SA5=d$age>=60))
  out <- list()
  for (ep in names(z[[1]])) {
    for (group in names(groups)) {
      if (ep=="alive_robust" && group %in% c("SA1","SA5")) next
      keep <- groups[[group]]
      y <- d[[ep]][keep]
      calc <- lapply(z,function(bb) {
        s <- bb[[ep]]
        update_score(y,s$q[keep],s$qd[keep],s$w[keep],!all(keep))
      })
      risk <- vapply(calc,"[[",numeric(1),"mu")
      V <- cluster_cov(do.call(cbind,lapply(calc,"[[","ic")),d$person_id[keep])
      rows <- rbindlist(lapply(1:3,function(k) pairs(risk,V,k,if(k==3) 5 else 4,labels[k])))
      out[[length(out)+1]] <- data.frame(site,analysis=group,imputation=j,endpoint=ep,rows)
    }
  }
  out <- rbindlist(out)
  if(mode=="primary"){
    copies <- list(out,transform(out[analysis=="primary"&endpoint=="alive_robust"],analysis="SA2"))
    if(co!="SHARE") copies[[3]] <- transform(out[analysis=="primary"],analysis="country",site=unique(d$country))
    if(co=="ELSA") copies[[4]] <- transform(out[analysis=="primary"&endpoint=="alive_improved"],
        analysis="SA3",endpoint="survivor_improved")
    out <- rbindlist(copies)
  }
  out
}

compare_tables <- function(actual,expected,key,fields) {
  actual <- as.data.table(actual)
  expected <- as.data.table(expected)
  setorderv(actual,key)
  setorderv(expected,key)
  stopifnot(nrow(actual)==nrow(expected),!anyDuplicated(actual[,..key]),
            all(vapply(key,function(k) all(actual[[k]]==expected[[k]]),logical(1))))
  dif <- abs(as.matrix(actual[,..fields])-as.matrix(expected[,..fields]))
  stopifnot(all(is.finite(dif)),max(dif)<1e-8)
  max(dif)
}

check_predictions <- function() {
  policy <- joint <- covariance <- list()
  for(co in c("HRS","ELSA","CHARLS","MHAS","SHARE")){
    mi <- readRDS(file.path("data_clean",paste0(co,"_impaired_mi10.rds")))
    for (j in seq_len(10L)) {
      d <- mi$data[[j]]
      for (mode in if(co=="ELSA") c("primary","SA4") else c("primary","SA3","SA4"))
        policy[[length(policy)+1L]] <- policy_results(co,j,d,co,mode)
      if(co=="SHARE") for (site in unique(d$country))
        policy[[length(policy)+1L]] <- policy_results(co,j,d,site,"country")
      both <- joint_results(co,j,d)
      joint[[length(joint)+1L]] <- both$est
      covariance[[length(covariance)+1L]] <- both$cov
    }
  }
  all <- rbindlist(c(policy,joint),use.names=TRUE)
  v <- rbindlist(covariance)
  fitted <- fread("results/stage1_lmtp_imputations.csv")
  joint_cov <- fread("results/stage1_joint_covariance.csv")
  error <- compare_tables(fitted[contrast!="interaction"],all,ids,c("estimate","se"))
  diff <- compare_tables(joint_cov,v,c("site","endpoint","imputation"),grep("^cov",names(v),value=TRUE))
  out <- data.frame(paired_rows=nrow(all),matrix_count=nrow(v),
      max_abs_estimate_se_error=error,max_abs_joint_covariance_error=diff)
  print(out)
  fwrite(out,file.path(root,"prediction_check.csv"))
}
if(!sys.nframe()) check_predictions()
