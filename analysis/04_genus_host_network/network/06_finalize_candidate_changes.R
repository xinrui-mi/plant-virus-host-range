#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
OLD <- "PLANTS_R1_ROOT/analysis/04_genus_host_network/tables"
old <- fread(file.path(OLD,"06_network_candidates.tsv"),sep="\t",showProgress=FALSE)
new <- fread(file.path(OUT,"tables/06_network_candidates.tsv"),sep="\t",showProgress=FALSE)
allm <- fread(file.path(OUT,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE)
th <- fread(file.path(OUT,"tables/05_candidate_thresholds.tsv"),sep="\t",showProgress=FALSE)
old_set<-old$virus_node; new_set<-new$virus_node; union_set<-sort(union(old_set,new_set))
ch <- data.table(virus_node=union_set, old_candidate=union_set %in% old_set, new_candidate=union_set %in% new_set)
ch[, status:=fifelse(old_candidate&new_candidate,"retained",fifelse(old_candidate,"lost_D0_only","new_D2_only"))]
cur <- allm[match(ch$virus_node,allm$virus_node),.(host_family_n,bridge_score,qc_pass_VC80_support,candidate)]
ch <- cbind(ch,cur)
ch[, fails_host_breadth:=host_family_n < th$host_breadth_cutoff]
ch[, fails_bridge:=bridge_score < th$bridge_cutoff]
ch[, fails_support:=qc_pass_VC80_support < th$support_cutoff]
ch[, primary_reason:=""]
for(i in seq_len(nrow(ch))){
  if(ch$status[i]=="lost_D0_only"){
    bits<-c()
    if(ch$fails_host_breadth[i]) bits<-c(bits,paste0("host_family_n=",ch$host_family_n[i],"<",th$host_breadth_cutoff))
    if(ch$fails_bridge[i]) bits<-c(bits,paste0("bridge_score=",signif(ch$bridge_score[i],6),"<",signif(th$bridge_cutoff,6)))
    if(ch$fails_support[i]) bits<-c(bits,paste0("VC80_support=",ch$qc_pass_VC80_support[i],"<",th$support_cutoff))
    ch$primary_reason[i]<-paste(bits,collapse="; ")
  }
}
ch[, reason_summary:=fifelse(status=="lost_D0_only","D2 q95 host-breadth cutoff rose 32 -> 37; below cutoff in D2","same candidate status in D0 and D2")]
fwrite(ch,file.path(OUT,"tables/22_D0_vs_D2_candidate_changes.tsv"),sep="\t",quote=FALSE,na="")
cat("CANDIDATE CHANGE TABLE DONE\n"); print(ch)
