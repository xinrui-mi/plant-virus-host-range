#!/usr/bin/env Rscript
# 06A - candidate external biological evidence + systematic VIPDB context.
# Reuses frozen LOCKED FINAL EPPO/IPPC/ICTV/literature evidence (no new search).
# Regenerates systematic VIPDB table for ALL network genera from corrected VIPDB D2 408/1331.
suppressPackageStartupMessages(library(data.table))
OUT <- "PLANTS_R1_ROOT/outputs/20_candidate_contextualization"
N19 <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
VIP <- "PLANTS_R1_ROOT/R1_taxid_review/final_deliverables/vipdb_formal_D2_scope"
EXT <- "EXTERNAL_ROOT/priority_genus_external_evidence_LOCKED_FINAL"
std_text <- function(x){z<-as.character(x);z[is.na(z)]<-"";trimws(gsub("[[:space:]]+"," ",z))}
present <- function(x) std_text(x)!=""
collapse_unique <- function(x){z<-sort(unique(std_text(x)));z<-z[nzchar(z)];if(!length(z)) "" else paste(z,collapse=";")}
gen_eligible <- function(rank,gen) tolower(std_text(rank)) %in% c("species","genus") & present(gen)
cand <- fread(file.path(N19,"tables/06_network_candidates.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
allnet <- fread(file.path(N19,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
assoc <- fread(file.path(OUT,"input/02_formal_association_master_D2_corrected.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
viprel <- fread(file.path(VIP,"02_D2_408_relation_records.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
vipid <- fread(file.path(VIP,"01_D2_408_virus_identity.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
ext <- fread(file.path(EXT,"priority_genus_external_evidence_FINAL.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
setnames(ext, old=c("Genus","Family"), new=c("virus_genus","virus_family"))
# lock checks
stopifnot(nrow(viprel)==1331L, uniqueN(viprel$virus_taxid)==408L, nrow(vipid)==408L)
# current ICTV genus mapping from corrected formal D2 association
tax_genus <- unique(assoc[gen_eligible(virus_ictv_match_rank,virus_genus)&present(virus_taxid),
                          .(virus_taxid=std_text(virus_taxid),virus_node=std_text(virus_genus))])
# mapping uniqueness audit: taxid -> #distinct current ICTV genera
map_audit <- tax_genus[,.(n_current_genus=uniqueN(virus_node), genera=collapse_unique(virus_node)),by=virus_taxid]
# VIPDB taxids (408)
vip_taxids <- unique(viprel[present(virus_taxid),.(virus_taxid=std_text(virus_taxid))])
matched <- merge(vip_taxids,map_audit,by="virus_taxid",all.x=TRUE)
matched[, mapped:=!is.na(n_current_genus)]
matched[is.na(n_current_genus),`:=`(n_current_genus=0L,generas="")]
matched[, n_current_genus:=as.integer(n_current_genus)]
audit <- data.table(
  metric=c("VIPDB_D2_taxid_n","VIPDB_taxid_mapped_to_current_ICTV_genus_n","VIPDB_taxid_unmapped_n",
           "VIPDB_taxid_with_unique_current_genus_n","VIPDB_taxid_with_multiple_current_genus_n"),
  value=c(nrow(vip_taxids),sum(matched$mapped),sum(!matched$mapped),
          sum(matched$n_current_genus==1L),sum(matched$n_current_genus>1L)))
# systematic VIPDB coverage per network genus (join VIPDB taxid to current ICTV genus)
vg <- merge(tax_genus, vip_taxids, by="virus_taxid")
vipgen <- vg[,.(VIPDB_documented_vector=TRUE,VIPDB_matched_taxid_n=uniqueN(virus_taxid)),by=virus_node]
allctx <- merge(allnet, vipgen, by="virus_node", all.x=TRUE)
allctx[is.na(VIPDB_documented_vector),VIPDB_documented_vector:=FALSE]
allctx[is.na(VIPDB_matched_taxid_n),VIPDB_matched_taxid_n:=0L]
fwrite(allctx,file.path(OUT,"tables/25_network_genus_VIPDB_systematic_context.tsv"),sep="\t",quote=FALSE,na="")
fwrite(matched,file.path(OUT,"source_proof/04_VIPDB_taxid_to_ICTV_genus_mapping.tsv"),sep="\t",quote=FALSE,na="")
fwrite(audit,file.path(OUT,"qc/07_VIPDB_mapping_audit.tsv"),sep="\t",quote=FALSE,na="")
# candidate-only external evidence matrix (reuse locked evidence; no new search)
cols <- c("virus_genus","virus_family","Representative documented member","Host/disease context",
          "Vector/transmission context","Representative official/curated source","Representative biology reference")
setnames(ext,"Representative documented member","representative_species_or_member")
cols[3] <- "representative_species_or_member"
legacy <- ext[,..cols]
cand_genus <- cand$virus_node
missing <- setdiff(cand_genus, legacy$virus_genus)
gate <- data.table(status=if(length(missing))"GATE_REQUIRED" else "PASS",
                   candidate_n=length(cand_genus),legacy_matched_n=length(cand_genus)-length(missing),
                   missing_candidate_genera=if(length(missing))paste(missing,collapse=";") else "")
out <- merge(cand, legacy, by.x="virus_node", by.y="virus_genus", all.x=TRUE)
out <- merge(out, vipgen, by="virus_node", all.x=TRUE)
out[is.na(VIPDB_documented_vector),VIPDB_documented_vector:=FALSE]
out[is.na(VIPDB_matched_taxid_n),VIPDB_matched_taxid_n:=0L]
fwrite(out,file.path(OUT,"tables/26_candidate_external_evidence_matrix.tsv"),sep="\t",quote=FALSE,na="")
fwrite(gate,file.path(OUT,"qc/08_06A_gate_status.tsv"),sep="\t",quote=FALSE,na="")
cat("06A DONE\n"); print(audit); print(gate)
cat("candidates:",paste(cand_genus,collapse="; "),"\n")
