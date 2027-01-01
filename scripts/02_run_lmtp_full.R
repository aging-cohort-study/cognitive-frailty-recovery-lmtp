data.table::setDTthreads(1L)
# Run from the project root. No network dependency.
source("scripts/stage1_estimates.R")

main <- function() {
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  dir.create("results",showWarnings=FALSE)
  dir.create(joint_dir,showWarnings=FALSE)
  args <- commandArgs(trailingOnly=TRUE)
  stages <- if (length(args)) args else c("impute","uploads","tables","policies","joint","pool")
  stopifnot(all(stages %in% c("impute","uploads","tables","policies","joint","pool","resume")))
  workers <- max(1L,min(8L,as.integer(Sys.getenv("STAGE1_WORKERS","8"))))
  stopifnot(workers>=1L)
  if ("impute"%in%stages) run_mi(workers)
  if ("uploads"%in%stages) make_uploads()
  if ("tables"%in%stages) {
    status <- system2(Sys.getenv("ANALYSIS_PYTHON","python"),c("-B","scripts/stage1_tables.py"))
    stopifnot(status==0L)
  }
  if (any(c("policies","resume") %in% stages)) {
    jobs <- stage_jobs()
    if ("resume"%in%stages) jobs <- Filter(function(j)!file.exists(stage_path(j)),jobs)
    if (length(jobs)) run_stage_jobs(jobs,workers)
  }
  if (any(c("joint","resume") %in% stages)) {
    jobs <- joint_jobs()
    if ("resume"%in%stages) jobs <- Filter(function(j)!file.exists(joint_path(j$cohort,j$imputation)),jobs)
    if (length(jobs)) run_stage_jobs(jobs,workers,"scripts/stage1_joint.R","fit_joint")
  }
  if ("pool"%in%stages) collect_full(min(workers,6L))
}
if (sys.nframe()==0L) main()
