#!/usr/bin/env Rscript
# 06B - Fisher exact tests + support distribution, frozen design.
suppressPackageStartupMessages(library(data.table))
OUT <- "PLANTS_R1_ROOT/outputs/20_candidate_contextualization"
ctx <- fread(file.path(OUT,"tables/25_network_genus_VIPDB_systematic_context.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
thr <- fread("PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization/tables/05_candidate_thresholds.tsv",sep="\t",showProgress=FALSE)
as_flag <- function(x){if(is.logical(x))return(x);toupper(trimws(as.character(x))) %in% c("TRUE","T","1","YES","Y")}
ctx[, candidate:=as_flag(candidate)]
ctx[, VIPDB_documented_vector:=as_flag(VIPDB_documented_vector)]
ctx[, qc_pass_VC80_support:=as.numeric(qc_pass_VC80_support)]
ctx[, sequence_n:=as.numeric(sequence_n)]
support_cutoff <- as.numeric(thr$support_cutoff[1])
ctx[, `:=`(support_cutoff=support_cutoff,support_eligible=qc_pass_VC80_support>=support_cutoff,
           log1p_VC80_support=log1p(qc_pass_VC80_support),log1p_sequence_n=log1p(sequence_n),
           vector_binary=as.integer(VIPDB_documented_vector))]
fisher_row <- function(d,label){
  tab<-table(candidate=factor(d$candidate,levels=c(FALSE,TRUE)),vector=factor(d$VIPDB_documented_vector,levels=c(FALSE,TRUE)))
  ft<-fisher.test(tab)
  data.table(analysis_set=label,support_cutoff=support_cutoff,genus_n=nrow(d),
    candidate_n=sum(d$candidate),noncandidate_n=sum(!d$candidate),
    candidate_vector_n=sum(d$candidate & d$VIPDB_documented_vector),
    candidate_no_vector_n=sum(d$candidate & !d$VIPDB_documented_vector),
    noncandidate_vector_n=sum(!d$candidate & d$VIPDB_documented_vector),
    noncandidate_no_vector_n=sum(!d$candidate & !d$VIPDB_documented_vector),
    fisher_odds_ratio=unname(ft$estimate),fisher_ci_low=unname(ft$conf.int[1]),
    fisher_ci_high=unname(ft$conf.int[2]),fisher_p=ft$p.value)
}
enrich<-rbind(fisher_row(ctx,"all_network_genera"),fisher_row(ctx[support_eligible==TRUE],"support_eligible_genera"))
fwrite(enrich,file.path(OUT,"tables/27_candidate_VIPDB_support_eligible_enrichment.tsv"),sep="\t")
grstat <- function(d,g) data.table(group=g,n=nrow(d),
  support_min=min(d$qc_pass_VC80_support),support_q1=as.numeric(quantile(d$qc_pass_VC80_support,.25)),
  support_median=median(d$qc_pass_VC80_support),support_q3=as.numeric(quantile(d$qc_pass_VC80_support,.75)),
  support_max=max(d$qc_pass_VC80_support),support_eligible_n=sum(d$support_eligible))
cand_rows<-ctx[candidate==TRUE]; bg_rows<-ctx[candidate==FALSE]
dist<-rbindlist(list(grstat(cand_rows,"candidate"),grstat(bg_rows,"background")))
fwrite(dist,file.path(OUT,"qc/09_candidate_background_support_distribution.tsv"),sep="\t")
ov<-data.table(metric=c("candidate_support_min","candidate_support_max","background_support_min","background_support_max",
                        "support_ranges_overlap","candidate_all_in_support_eligible","candidate_vector_n","candidate_total_n"),
               value=c(min(cand_rows$qc_pass_VC80_support),max(cand_rows$qc_pass_VC80_support),
                       min(bg_rows$qc_pass_VC80_support),max(bg_rows$qc_pass_VC80_support),
                       max(cand_rows$qc_pass_VC80_support)>=min(bg_rows$qc_pass_VC80_support),
                       all(cand_rows$support_eligible),sum(cand_rows$VIPDB_documented_vector),nrow(cand_rows)))
fwrite(ov,file.path(OUT,"qc/10_support_overlap_check.tsv"),sep="\t")
mtab<-ctx[,.(virus_node,virus_family,candidate=as.integer(candidate),VIPDB_documented_vector=as.integer(VIPDB_documented_vector),
             vector_binary,qc_pass_VC80_support,sequence_n,log1p_VC80_support,log1p_sequence_n,
             support_eligible=as.integer(support_eligible),support_cutoff)]
fwrite(mtab,file.path(OUT,"input/04_06B_model_input.tsv"),sep="\t",quote=FALSE,na="")
cat("06B PREP DONE\n");print(enrich);print(dist);print(ov)
