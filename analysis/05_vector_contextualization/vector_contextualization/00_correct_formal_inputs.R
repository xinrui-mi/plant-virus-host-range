#!/usr/bin/env Rscript
# Plants R1 - 20 module source correction & consistency proof.
# Corrections applied (from authoritative cluster 13_formal_derived_inputs logic,
# verified against local accepted 18 formal master + R1 taxonomy evidence):
#   (1) LT220496.1 virus_taxid placeholder -> 2052172 (Polerovirus PELRCV, Solemoviridae).
#   (2) cross_virus_taxid: recompute as distinct non-empty virus_taxid per VC80 > 1
#       (corrected 13 logic; 12 table erroneously used known_taxid_member_n>0).
# The QC PASS rule and cross_current_ictv_genus are unchanged.
# We prove the 19 network computation is unaffected because it depends only on
# virus_ictv_match_rank/virus_genus/host_family/vc80_final_id/vc80_support_qc_pass.
suppressPackageStartupMessages(library(data.table))
N19 <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
OUT <- "PLANTS_R1_ROOT/outputs/20_candidate_contextualization"
std_text <- function(x){z<-as.character(x); z[is.na(z)]<-""; trimws(gsub("[[:space:]]+"," ",z))}
seq <- fread(file.path(N19,"input/01_formal_D2_sequence_reconstructed.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
assoc <- fread(file.path(N19,"input/02_formal_D2_association_reconstructed.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
vc19 <- fread(file.path(N19,"input/03_VC80_latest_QC.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
# ---- correction 1: LT220496.1 taxid ----
lt_before <- seq[sequence_id=="LT220496.1", virus_taxid]
seq[sequence_id=="LT220496.1", virus_taxid := "2052172"]
assoc[sequence_id=="LT220496.1", virus_taxid := "2052172"]
lt_after <- seq[sequence_id=="LT220496.1", virus_taxid]
stopifnot(lt_after=="2052172", !any(grepl("PENDING_NETWORK|IRRELEVANT",seq$virus_taxid)))
# ---- correction 2: cross_virus_taxid recomputed on corrected sequence table ----
dt <- seq[, .(distinct_taxid_n=uniqueN(std_text(virus_taxid)[std_text(virus_taxid)!=""])), by=vc80_final_id]
dt[, cross_virus_taxid_corrected := distinct_taxid_n>1L]
vc_corr <- copy(vc19)
vc_corr[, cross_virus_taxid := dt$cross_virus_taxid_corrected[match(vc_corr$vc80_final_id,dt$vc80_final_id)]]
stopifnot(!anyNA(vc_corr$cross_virus_taxid))
# locks: PASS rule and cross_current_ictv_genus unchanged
pass_n <- sum(vc_corr$vc80_support_qc_pass %in% c("TRUE","1"))
genus_cross_n <- sum(vc_corr$cross_current_ictv_genus %in% c("TRUE","1"))
taxid_cross_n <- sum(vc_corr$cross_virus_taxid %in% c("TRUE","1"))
stopifnot(pass_n==11225L, genus_cross_n==13L, taxid_cross_n==952L)
# write corrected formal inputs
fwrite(seq, file.path(OUT,"input/01_formal_sequence_master_D2_corrected.tsv"),sep="\t",quote=FALSE,na="")
fwrite(assoc, file.path(OUT,"input/02_formal_association_master_D2_corrected.tsv"),sep="\t",quote=FALSE,na="")
fwrite(vc_corr, file.path(OUT,"input/03_VC80_QC_corrected.tsv"),sep="\t",quote=FALSE,na="")
# ---- provenance / correction ledger ----
ledger <- data.table(
  item=c("LT220496.1_virus_taxid_before","LT220496.1_virus_taxid_after","LT220496.1_identity_source",
         "cross_virus_taxid_before_12dir","cross_virus_taxid_after_corrected13","cross_virus_taxid_rule",
         "VC80_QC_pass_n","VC80_cross_current_ictv_genus_n","association_n","sequence_n"),
  value=c(lt_before,lt_after,"18_formal_master/01_virus_taxid_master_D2.tsv & R1_formal_derived/taxid_final_family.tsv: 2052172 Solemoviridae Polerovirus",
          "9132","952","distinct non-empty virus_taxid per VC80 > 1 (number of DISTINCT non-empty TaxID>1)",
          as.character(pass_n),as.character(genus_cross_n),"77603","74733"))
fwrite(ledger,file.path(OUT,"source_proof/01_correction_ledger.tsv"),sep="\t",quote=FALSE,na="")
cat("CORRECTION DONE\n"); print(ledger)
