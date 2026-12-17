#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(igraph)})
source("PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization/scripts/19_network_helpers.R")
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
assoc <- fread(file.path(OUT,"input/02_formal_D2_association_reconstructed.tsv"), sep="\t", showProgress=FALSE)
a <- assoc[current_ictv_genus_eligible(virus_ictv_match_rank,virus_genus) & present(host_family) & vc80_support_qc_pass %in% TRUE]
long <- unique(a[,.(virus_node=std_text(virus_genus),host_family=std_text(host_family),vc80_final_id)])
res <- network_metrics(long,"virus_node",SEED,TRUE)
metric <- res$metrics
mode_value <- function(x){z<-std_text(x); z<-z[z!=""]; if(!length(z)) return(""); tt<-sort(table(z),decreasing=TRUE); sort(names(tt)[tt==max(tt)])[1]}
meta <- assoc[current_ictv_genus_eligible(virus_ictv_match_rank,virus_genus), .(
  virus_family=mode_value(virus_family), host_order_n=uniqueN(host_order[present(host_order)]),
  country_n=uniqueN(country[present(country)]), continent_n=uniqueN(continent[present(continent)]),
  sequence_n=uniqueN(sequence_id)), by=.(virus_node=std_text(virus_genus))]
meta <- assoc[current_ictv_genus_eligible(virus_ictv_match_rank,virus_genus), .(
  virus_family=mode_value(virus_family), host_order_n=uniqueN(host_order[present(host_order)]),
  country_n=uniqueN(country[present(country)]), continent_n=uniqueN(continent[present(continent)]),
  sequence_n=uniqueN(sequence_id)), by=.(virus_node=std_text(virus_genus))]
metric <- merge(metric,meta,by="virus_node",all.x=TRUE); setorder(metric,-candidate,-candidate_score,-host_family_n)
fwrite(long,file.path(OUT,"tables/01_network_input_current_ICTV_genus_host_family_VC80.tsv"),sep="\t",quote=FALSE,na="")
fwrite(res$edge_weights,file.path(OUT,"tables/02_network_edge_weights.tsv"),sep="\t",quote=FALSE,na="")
fwrite(res$module_map[,.(name,node_type=ifelse(startsWith(name,"V:"),"virus_genus","host_family"),module_id)],file.path(OUT,"tables/03_network_node_module_map.tsv"),sep="\t",quote=FALSE,na="")
fwrite(metric,file.path(OUT,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",quote=FALSE,na="")
fwrite(res$thresholds,file.path(OUT,"tables/05_candidate_thresholds.tsv"),sep="\t",quote=FALSE,na="")
fwrite(metric[candidate==TRUE],file.path(OUT,"tables/06_network_candidates.tsv"),sep="\t",quote=FALSE,na="")
cross_diag <- a[,.(cross_genus_VC80_n=uniqueN(vc80_final_id[cross_current_ictv_genus%in%TRUE]),all_VC80_n=uniqueN(vc80_final_id)),by=.(virus_node=std_text(virus_genus))]
cross_diag[,cross_genus_fraction:=cross_genus_VC80_n/pmax(all_VC80_n,1)]
fwrite(cross_diag,file.path(OUT,"tables/07_cross_genus_VC80_diagnostic_by_genus.tsv"),sep="\t",quote=FALSE,na="")
qc <- data.table(metric=c("network_genus_n","host_family_n","weighted_edges_n","modules_n","modularity","candidate_n","host_breadth_cutoff","bridge_cutoff","support_cutoff"),
                 value=c(nrow(metric),uniqueN(long$host_family),nrow(res$edge_weights),uniqueN(res$module_map$module_id),res$modularity,sum(metric$candidate),res$thresholds$host_breadth_cutoff,res$thresholds$bridge_cutoff,res$thresholds$support_cutoff))
fwrite(qc,file.path(OUT,"qc/01_Fig5_main_QC.tsv"),sep="\t",quote=FALSE,na="")
cat("05A MAIN DONE\n"); print(qc); print(res$thresholds); print(metric[candidate==TRUE,.(virus_node,host_family_n,bridge_score,candidate_score,qc_pass_VC80_support)])
