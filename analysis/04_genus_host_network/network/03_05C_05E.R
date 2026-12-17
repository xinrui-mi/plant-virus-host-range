#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(igraph)})
source("PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization/scripts/19_network_helpers.R")
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
assoc <- fread(file.path(OUT,"input/02_formal_D2_association_reconstructed.tsv"),sep="\t",showProgress=FALSE)
vc <- fread(file.path(OUT,"input/03_VC80_latest_QC.tsv"),sep="\t",showProgress=FALSE)
long_main <- fread(file.path(OUT,"tables/01_network_input_current_ICTV_genus_host_family_VC80.tsv"),sep="\t",showProgress=FALSE)
full <- fread(file.path(OUT,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE)
# ---- 05C: RdRp65 operational-unit replacement network; no re-clustering, no candidate calling.
a <- assoc[present(rdrp_operational_cluster_id)&present(host_family)&vc80_support_qc_pass%in%TRUE]
long65 <- unique(a[,.(virus_node=std_text(rdrp_operational_cluster_id),host_family=std_text(host_family),vc80_final_id)])
r65 <- network_metrics(long65,"virus_node",SEED+600000L,FALSE)
m65 <- r65$metrics
fwrite(long65,file.path(OUT,"tables/13_RdRP65_network_input.tsv"),sep="\t",quote=FALSE,na="")
fwrite(r65$edge_weights,file.path(OUT,"tables/14_RdRP65_network_edges.tsv"),sep="\t",quote=FALSE,na="")
fwrite(m65,file.path(OUT,"tables/15_RdRP65_network_metrics.tsv"),sep="\t",quote=FALSE,na="")
cmp <- rbind(
 data.table(network="current_ICTV_genus",node_n=nrow(full),host_breadth_median=median(full$host_family_n),host_breadth_q95=safe_quantile(full$host_family_n,.95),bridge_median=median(full$bridge_score),bridge_q95=safe_quantile(full$bridge_score,.95)),
 data.table(network="RdRP65",node_n=nrow(m65),host_breadth_median=median(m65$host_family_n),host_breadth_q95=safe_quantile(m65$host_family_n,.95),bridge_median=median(m65$bridge_score),bridge_q95=safe_quantile(m65$bridge_score,.95)))
fwrite(cmp,file.path(OUT,"tables/16_formal_genus_vs_RdRP65_network_summary.tsv"),sep="\t",quote=FALSE,na="")
# ---- 05E: remove only the latest formal cross-current-ICTV-genus diagnostic VC80 units.
pure_ids <- vc[vc80_support_qc_pass%in%TRUE & !cross_current_ictv_genus,vc80_final_id]
pure <- long_main[vc80_final_id%in%pure_ids]
rpu <- network_metrics(pure,"virus_node",SEED+650000L,TRUE)
mpu <- rpu$metrics
fwrite(mpu,file.path(OUT,"tables/19_genus_pure_VC80_network_metrics_sensitivity.tsv"),sep="\t",quote=FALSE,na="")
cmpe <- merge(full[,.(virus_node,main_host_family_n=host_family_n,main_bridge_score=bridge_score,main_candidate=candidate,main_candidate_score=candidate_score)],
              mpu[,.(virus_node,pure_host_family_n=host_family_n,pure_bridge_score=bridge_score,pure_candidate=candidate,pure_candidate_score=candidate_score)],by="virus_node",all=TRUE)
cmpe[,candidate_agreement:=main_candidate==pure_candidate]
fwrite(cmpe,file.path(OUT,"tables/20_cross_genus_VC80_network_sensitivity_comparison.tsv"),sep="\t",quote=FALSE,na="")
main_set<-sort(unique(full[candidate%in%TRUE,virus_node])); pure_set<-sort(unique(mpu[candidate%in%TRUE,virus_node])); shared_set<-intersect(main_set,pure_set); union_set<-union(main_set,pure_set)
change<-data.table(virus_node=union_set); change[,status:=fifelse(virus_node%in%shared_set,"shared_candidate",fifelse(virus_node%in%main_set,"main_only","genus_pure_only"))]
fwrite(change,file.path(OUT,"tables/21_cross_genus_VC80_candidate_set_changes.tsv"),sep="\t",quote=FALSE,na="")
jaccard<-if(length(union_set))length(shared_set)/length(union_set) else NA_real_; retention<-if(length(main_set))length(shared_set)/length(main_set) else NA_real_; pure_shared<-if(length(pure_set))length(shared_set)/length(pure_set) else NA_real_
qc <- data.table(metric=c("main_VC80_n","genus_pure_VC80_n","main_candidate_n","pure_candidate_n","shared_candidate_n","candidate_union_n","candidate_set_Jaccard","main_candidate_retention_fraction","genus_pure_candidate_shared_fraction","all_node_classification_agreement"),
                 value=c(uniqueN(long_main$vc80_final_id),uniqueN(pure$vc80_final_id),length(main_set),length(pure_set),length(shared_set),length(union_set),jaccard,retention,pure_shared,mean(cmpe$candidate_agreement,na.rm=TRUE)))
fwrite(qc,file.path(OUT,"qc/03_Fig5_cross_genus_VC80_sensitivity_QC.tsv"),sep="\t",quote=FALSE,na="")
cat("05C/05E DONE\n"); print(cmp); print(qc); print(change)
