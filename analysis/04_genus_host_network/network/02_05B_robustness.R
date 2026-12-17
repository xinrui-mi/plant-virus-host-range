#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(igraph); library(parallel)})
source("PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization/scripts/19_network_helpers.R")
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
ITER <- as.integer(Sys.getenv("FIG5_ROBUSTNESS_ITER","200")); FRAC <- 0.80
NCORES <- as.integer(Sys.getenv("NETWORK_MC_CORES","2"))
long <- fread(file.path(OUT,"tables/01_network_input_current_ICTV_genus_host_family_VC80.tsv"),sep="\t",showProgress=FALSE)
full <- fread(file.path(OUT,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE)
clusters <- sort(unique(long$vc80_final_id))
set.seed(SEED+500000L)
worker <- function(it){
  set.seed(SEED+500000L+it)
  keep <- sample(clusters,max(2L,floor(length(clusters)*FRAC)),replace=FALSE)
  r <- network_metrics(long[vc80_final_id%in%keep],"virus_node",SEED+it,TRUE)
  m <- r$metrics[,.(virus_node,host_family_n,qc_pass_VC80_support,bridge_score,candidate_score,candidate)]
  m[,iteration:=it]; m
}
cat("05B: starting fresh",ITER,"replicates on",NCORES,"cores; no historical reuse\n")
rr <- mclapply(seq_len(ITER),worker,mc.cores=NCORES,mc.preschedule=TRUE,mc.cleanup=TRUE)
if(any(vapply(rr,function(x) inherits(x,"try-error"),logical(1)))) stop("05B worker error")
longr <- rbindlist(rr,fill=TRUE)
fwrite(longr,file.path(OUT,"tables/08_network_80pct_VC80_resampling_long.tsv"),sep="\t",quote=FALSE,na="")
rec <- longr[,.(iteration_present_n=as.integer(uniqueN(iteration)),
                iteration_candidate_n=as.integer(sum(candidate,na.rm=TRUE)),
                median_host_family_n=as.numeric(median(host_family_n,na.rm=TRUE)),
                median_bridge_score=as.numeric(median(bridge_score,na.rm=TRUE)),
                median_candidate_score=as.numeric(median(candidate_score,na.rm=TRUE))),by=virus_node]
rec <- merge(full[,.(virus_node,full_candidate=candidate,full_candidate_score=candidate_score,full_host_family_n=host_family_n,full_bridge_score=bridge_score)],rec,by="virus_node",all.x=TRUE)
rec[is.na(iteration_present_n),`:=`(iteration_present_n=0L,iteration_candidate_n=0L,median_host_family_n=NA_real_,median_bridge_score=NA_real_,median_candidate_score=NA_real_)]
rec[, candidate_recurrence:=iteration_candidate_n/as.numeric(ITER)]
rec[, recovery_given_present:=ifelse(iteration_present_n>0,iteration_candidate_n/as.numeric(iteration_present_n),0)]
setorder(rec,-full_candidate,-candidate_recurrence,-full_candidate_score)
fwrite(rec,file.path(OUT,"tables/09_candidate_recurrence.tsv"),sep="\t",quote=FALSE,na="")
stab <- longr[,{z<-merge(.SD,full[,.(virus_node,full_candidate_score=candidate_score,full_bridge=bridge_score,full_breadth=host_family_n)],by="virus_node")
  list(candidate_score_spearman=as.numeric(cor(z$candidate_score,z$full_candidate_score,method="spearman",use="complete.obs")),
       bridge_spearman=as.numeric(cor(z$bridge_score,z$full_bridge,method="spearman",use="complete.obs")),
       breadth_spearman=as.numeric(cor(z$host_family_n,z$full_breadth,method="spearman",use="complete.obs")))},by=iteration]
fwrite(stab,file.path(OUT,"tables/10_network_metric_stability.tsv"),sep="\t",quote=FALSE,na="")
grid <- CJ(host_q=c(.90,.95,.975),bridge_q=c(.50,.75,.90),support_cutoff=c(5L,10L,20L)); out<-list(); k<-0L
for(i in seq_len(nrow(grid))){g<-grid[i];hc<-ceiling(safe_quantile(full$host_family_n,g$host_q)-1e-12);bnz<-full$bridge_score[is.finite(full$bridge_score)&full$bridge_score>0];bc<-if(length(bnz))safe_quantile(bnz,g$bridge_q) else 0;z<-full[,.(virus_node)];z[,candidate:=full$host_family_n>=hc & full$bridge_score>=bc & full$qc_pass_VC80_support>=g$support_cutoff];z[,`:=`(host_q=g$host_q,bridge_q=g$bridge_q,support_cutoff=g$support_cutoff,host_cutoff=hc,bridge_cutoff=bc)];k<-k+1L;out[[k]]<-z}
th <- rbindlist(out)
fwrite(th,file.path(OUT,"tables/11_candidate_threshold_perturbation_long.tsv"),sep="\t",quote=FALSE,na="")
ths <- th[,.(candidate_scenario_rate=as.numeric(mean(candidate)),candidate_scenario_n=as.integer(sum(candidate))),by=.(host_q,bridge_q,support_cutoff,host_cutoff,bridge_cutoff)]
fwrite(ths,file.path(OUT,"tables/12_candidate_threshold_perturbation_summary.tsv"),sep="\t",quote=FALSE,na="")
fc <- rec[full_candidate==TRUE,candidate_recurrence]
qc <- data.table(metric=c("iterations","resample_fraction","full_candidate_n","full_candidate_median_recurrence","full_candidate_min_recurrence","resampled_VC80_n"),
                 value=as.numeric(c(ITER,FRAC,sum(full$candidate),if(length(fc))median(fc) else NA_real_,if(length(fc))min(fc) else NA_real_,floor(length(clusters)*FRAC))))
fwrite(qc,file.path(OUT,"qc/02_Fig5_robustness_QC.tsv"),sep="\t",quote=FALSE,na="")
cat("05B DONE\n"); print(qc); print(head(rec[full_candidate==TRUE,.(virus_node,iteration_present_n,iteration_candidate_n,recovery_given_present,candidate_recurrence)],20))
