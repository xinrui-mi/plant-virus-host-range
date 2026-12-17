#!/usr/bin/env Rscript
# Reconcile D0 (269) vs D2 (199) network virus-genus nodes; explain each exit/entry.
suppressPackageStartupMessages(library(data.table))
D0TAB <- "PLANTS_R1_ROOT/analysis/04_genus_host_network/tables"
N19 <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
OUT <- "PLANTS_R1_ROOT/outputs/20_candidate_contextualization"
std_text <- function(x){z<-as.character(x);z[is.na(z)]<-"";trimws(gsub("[[:space:]]+"," ",z))}
present <- function(x) std_text(x)!=""
gen_eligible <- function(rank,gen) tolower(std_text(rank)) %in% c("species","genus") & present(gen)
d0 <- fread(file.path(D0TAB,"04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
m2 <- fread(file.path(N19,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
d0set <- d0$virus_node; d2set <- m2$virus_node
retained <- intersect(d0set,d2set); exited <- setdiff(d0set,d2set); entered <- setdiff(d2set,d0set)
# full R1 association table (all categories) for exit reason classification
a <- fread("PLANTS_R1_ROOT/outputs/stage20_reconstruct/final_R1/results/20_three_source_association_master_R1.tsv",sep="\t",showProgress=FALSE,colClasses="character")
# corrected D2 association (A+C only)
d2a <- fread(file.path(OUT,"input/02_formal_association_master_D2_corrected.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
vc <- fread(file.path(OUT,"input/03_VC80_QC_corrected.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
pass_ids <- vc[vc80_support_qc_pass %in% c("TRUE","1"), vc80_final_id]
classify <- function(g){
  # full-category presence by this genus (current ICTV eligible)
  af <- a[gen_eligible(virus_ictv_match_rank,virus_genus) & std_text(virus_genus)==g]
  if(nrow(af)==0) return(c("no_current_ICTV_genus_anchor_in_full_R1","Genus not annotated at current ICTV species/genus rank anywhere in full R1 master"))
  cats <- unique(af$virus_biological_category)
  sat_only <- all(cats=="Satellite viruses and satellite nucleic acids")
  # D2 eligible subset
  d2g <- d2a[gen_eligible(virus_ictv_match_rank,virus_genus) & std_text(virus_genus)==g]
  if(sat_only) return(c("satellite_entity_excluded_from_D2","All associations are satellite viruses/nucleic acids; D2=A+C excludes satellite category"))
  if(nrow(d2g)==0) return(c("absent_from_D2_after_B_satellite_exclusion","No A/C association remains after excluding B non-plant and satellite entities"))
  d2g_has_host <- d2g[present(host_family)]
  if(nrow(d2g_has_host)==0) return(c("no_valid_host_family_in_D2","No association with valid host_family in D2"))
  d2g_pass <- d2g_has_host[vc80_final_id %in% pass_ids]
  if(nrow(d2g_pass)==0) return(c("no_QC_pass_VC80_support_in_D2","No VC80 QC-pass unit with valid host_family in D2"))
  anchor2 <- unique(d2g$virus_ictv_match_rank)
  if(!any(tolower(anchor2) %in% c("species","genus"))) return(c("lost_current_ICTV_anchor_in_D2","Current ICTV species/genus anchor absent in D2"))
  return(c("retained_but_below_network_threshold","Present with host+QC support but excluded by node construction (investigate)"))
}
res <- do.call(rbind,lapply(exited,function(g){cc<-classify(g);data.table(virus_node=g,status="exit_D0_only",reason_code=cc[1],reason_detail=cc[2])}))
ent <- data.table(virus_node=entered,status="enter_D2_only",reason_code="new_current_ICTV_genus_anchor_in_D2",reason_detail="Meets current ICTV genus + host_family + QC-pass VC80 in D2 but was absent in frozen D0 network")
ret <- data.table(virus_node=retained,status="retained",reason_code="eligible_both",reason_detail="Present in both D0 and D2 network node sets")
allnodes <- rbindlist(list(ret,res,ent))
# Torentivirus specific eligibility audit
tor <- a[std_text(virus_genus)=="Torentivirus"]
tor_d2 <- d2a[std_text(virus_genus)=="Torentivirus"]
tor_info <- data.table(
  check=c("in_D0_network_nodes","in_D2_network_nodes","full_R1_assoc_n","full_R1_categories",
          "D2_assoc_n","D2_current_ICTV_eligible_n","D2_host_family_n","D2_QCpassVC80_n","eligibility_reason"),
  value=c("Torentivirus"%in%d0set,"Torentivirus"%in%d2set,as.character(nrow(tor)),
          paste(unique(tor$virus_biological_category),collapse=";"),
          as.character(nrow(tor_d2)),
          as.character(nrow(tor_d2[gen_eligible(virus_ictv_match_rank,virus_genus)])),
          as.character(uniqueN(tor_d2$host_family[present(tor_d2$host_family)])),
          as.character(uniqueN(tor_d2[vc80_final_id%in%pass_ids,vc80_final_id])),
          if(nrow(tor)==0)"No Torentivirus association in full R1 master" else
            if(nrow(tor_d2)==0)"Excluded from D2 scope (A+C) after B/satellite exclusion" else
              "See D2 counts: not entering network due to ICTV-anchor/host/QC gate"))
# per-genus reason counts
reason_counts <- allnodes[status=="exit_D0_only",.N,by=reason_code]
fwrite(allnodes,file.path(OUT,"tables/23_D0_D2_network_node_reconciliation.tsv"),sep="\t",quote=FALSE,na="")
fwrite(reason_counts,file.path(OUT,"qc/05_exit_reason_summary.tsv"),sep="\t",quote=FALSE,na="")
fwrite(tor_info,file.path(OUT,"qc/06_Torentivirus_eligibility.tsv"),sep="\t",quote=FALSE,na="")
cat("NODE RECONCILIATION\n");cat("D0",length(d0set),"D2",length(d2set),"retained",length(retained),"exit",length(exited),"enter",length(entered),"net",length(d2set)-length(d0set),"\n")
print(reason_counts);print(tor_info)
