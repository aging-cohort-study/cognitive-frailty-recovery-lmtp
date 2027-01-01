data.table::setDTthreads(1L)
# Pool paired effects within an analysis, endpoint, site, contrast and metric.
# The MI-level covariance has already entered each paired SE, including RERI.
# A one-dimensional intercept-only REML profile cross-check prevents a local
# optimum or a fixed absolute optimizer tolerance from distorting small effects.
stage1_tau2 <- function(y, v) {
  stopifnot(length(y) > 1, all(is.finite(c(y,v))), all(v > 0))
  scale2 <- stats::median(v)
  y <- (y - mean(y)) / sqrt(scale2)
  v <- v / scale2
  score <- function(t) {
    w <- 1 / (v + t)
    mu <- sum(w*y) / sum(w)
    sum(w) - sum(w*w)/sum(w) - sum((w*(y-mu))^2)
  }
  deviance <- function(t) {
    w <- 1 / (v + t)
    log(sum(w)) - sum(log(w)) + sum(w*(y-sum(y*w)/sum(w))^2)
  }
  # For t >= ||y - mean(y)||^2, the restricted score cannot favor
  # larger t. Include the boundary even when there is an interior optimum.
  upper <- max(sum(y^2),max(v))
  grid <- c(0, exp(seq(log(min(v))-30, log(upper)+log(2), length.out=800L)))
  w <- 1 / outer(v, grid, "+")
  s <- colSums(w)
  residual <- y - rep(colSums(w*y)/s, each=length(y))
  scores <- s - colSums(w*w)/s - colSums((w*residual)^2)
  idx <- which(head(scores,-1L) < 0 & tail(scores,-1L) >= 0)
  roots <- vapply(idx, function(i)
    stats::uniroot(score,c(grid[i],grid[i+1L]),tol=1e-17,extendInt="no")$root,numeric(1))
  candidates <- c(0,roots)
  scale2 * candidates[which.min(vapply(candidates,deviance,numeric(1)))]
}

stage1_meta <- function(y, v, method) {
  scale2 <- stats::median(v)
  yi <- y / sqrt(scale2)
  vi <- v / scale2
  tau <- if (method=="REML") stage1_tau2(y,v)/scale2 else 0
  fit <- tryCatch(metafor::rma(yi=yi, vi=vi, method=method, test="z", level=95,
                      control=list(tau2.init=tau, threshold=1e-11 * max(1,tau),
                                   maxiter=2000L, stepadj=0.5, tol=1e-12)),
                  error=function(e) {
                    if (method!="REML" || !grepl("Fisher scoring",conditionMessage(e))) stop(e)
                    NULL
                  })
  # If Fisher scoring drifts to a different stationary point, use the optimal
  # restricted-likelihood variance component for the same rma inference.
  refit <- (method=="REML" && (is.null(fit) ||
            abs(fit$tau2-tau) > 1e-10 * max(min(vi), tau)))
  if (refit)
    fit <- metafor::rma(yi=yi,vi=vi,method=method,tau2=tau,test="z",level=95)
  stopifnot(fit$method==method,fit$k==length(y),fit$se>0)
  estimate <- as.numeric(fit$b)*sqrt(scale2)
  se <- fit$se*sqrt(scale2)
  tau2 <- fit$tau2*scale2
  w <- 1/(v+tau2)
  stopifnot(abs(estimate-weighted.mean(y,w))<1e-9,abs(se-sqrt(1/sum(w)))<1e-9)
  data.frame(method=method, k=fit$k, estimate=estimate, se=se, lower=fit$ci.lb*sqrt(scale2),
             upper=fit$ci.ub*sqrt(scale2), p_value=fit$pval, tau2=tau2, i2=fit$I2,
             h2=fit$H2, q=fit$QE, q_p=fit$QEp, profile_refit=as.integer(refit))
}

stage1_rubin <- function(z) {
  m <- nrow(z)
  stopifnot(m==10L,all(sort(z$imputation)==seq_len(m)))
  estimate <- mean(z$estimate)
  within <- mean(z$se^2)
  between <- stats::var(z$estimate)
  extra <- (1+1/m)*between
  total <- within + extra
  if (!is.finite(total) || total <= 0)
    stop("Non-positive Rubin variance for ",paste(z[1,c("analysis","endpoint","site","contrast","metric")],
                                                   collapse="/"))
  se <- sqrt(total)
  df <- if (extra==0) 1e30 else (m-1)*(total/extra)^2
  margin <- stats::qt(.975, df) * se
  p <- 2 * stats::pt(-abs(estimate/se),df)
  data.frame(m=m,estimate=estimate,se=se,within=within,between=between,total=total,
             df=df,lower=estimate-margin,upper=estimate+margin,p_value=p)
}

pool_full <- function(est, output_dir="results") {
  est <- as.data.frame(est)
  key <- c("analysis","endpoint","site","contrast","metric")
  counts <- c("n","persons","observed","events")
  numeric_cols <- c("imputation","estimate","se",counts,"folds","split_persons")
  stopifnot(all(c(key,numeric_cols) %in% names(est)), !anyNA(est[key]),
            !anyDuplicated(est[c(key,"imputation")]),
            all(is.finite(as.matrix(est[numeric_cols]))),all(est$se>=0),
            all(est$folds==5L),all(est$split_persons==0L),
            all(est$metric %in% c("theta_shift","theta_ref","rd","log_rr","reri","excess_rd")),
            all(est$events<=est$observed), all(est$observed<=est$n),all(est$persons<=est$n))
  groups <- function(x,fields)
    split(seq_len(nrow(x)),do.call(paste,c(x[fields],sep="\r")))
  cohort <- do.call(rbind,lapply(groups(est,key),function(ix) {
    z <- est[ix,]
    stopifnot(nrow(unique(z[counts]))==1L)
    cbind(z[1,key,drop=FALSE],stage1_rubin(z),z[1,counts,drop=FALSE])
  }))
  keep <- cohort[!cohort$metric %in% c("theta_shift","theta_ref"),]
  meta_key <- setdiff(key,"site")
  meta <- do.call(rbind,lapply(groups(keep,meta_key),function(ix) {
    z <- keep[ix,]
    stopifnot(nrow(z)==if (z$analysis[1]=="country") 21L else 5L,!anyDuplicated(z$site))
    do.call(rbind,lapply(c("REML","FE"),function(method)
      cbind(z[1,meta_key,drop=FALSE],stage1_meta(z$estimate,z$total,method))))
  }))
  rownames(cohort) <- rownames(meta) <- NULL
  # Keep log risks and their variances on the analysis scale. Add RR and
  # transformed confidence limits for reading individual sites directly.
  site_rr <- cohort$metric=="log_rr"
  cohort$display_metric <- ifelse(site_rr,"rr",cohort$metric)
  for (nm in c("estimate","lower","upper")) {
    v <- cohort[[nm]]
    v[site_rr] <- exp(v[site_rr])
    cohort[[paste0("display_",nm)]] <- v
  }
  rr <- meta$metric=="log_rr"
  meta$display_metric <- ifelse(rr,"rr",meta$metric)
  for (nm in c("estimate","lower","upper")) {
    v <- meta[[nm]]
    v[rr] <- exp(v[rr])
    meta[[paste0("display_",nm)]] <- v
  }
  # On the log scale abs() inverts protective RRs. An interval covering one
  # has E-value one, otherwise evaluate the limit closest to the null.
  evalue <- function(log_rr) {
    ratio <- exp(abs(log_rr))
    ratio + sqrt(ratio*(ratio-1))
  }
  meta$e_value <- meta$e_ci <- NA_real_
  meta$e_value[rr] <- evalue(meta$estimate[rr])
  lower <- meta$lower[rr]
  upper <- meta$upper[rr]
  meta$e_ci[rr] <- evalue(ifelse(lower>0,lower,ifelse(upper<0,upper,0)))
  stopifnot(all(meta$e_ci[rr]>=1),all(meta$e_value[rr]>=meta$e_ci[rr]),
            all(is.finite(meta$e_value[rr])),all(is.finite(meta$e_ci[rr])))
  for (x in list(cohort,meta[setdiff(names(meta),c("e_value","e_ci"))]))
    stopifnot(all(vapply(x,function(a) !is.numeric(a) || all(is.finite(a)), logical(1))))
  subsets <- list(lmtp_cohort=cohort,lmtp_meta=meta,
    subgroup=meta[meta$analysis %in% c("state1","state2","state3","age50_64","age65_74","age75plus","male","female"),],
    sensitivity=meta[meta$analysis %in% paste0("SA",1:5),],
    country=meta[meta$analysis=="country",],
    reri=meta[meta$contrast=="interaction",],
    odds=meta[grepl("_odds",meta$contrast,fixed=TRUE),])
  dir.create(output_dir,showWarnings=FALSE,recursive=TRUE)
  for (nm in names(subsets))
    utils::write.csv(subsets[[nm]],file.path(output_dir,paste0("stage1_",nm,".csv")),
                     row.names=FALSE,na="")
  invisible(list(cohort=cohort,meta=meta))
}
