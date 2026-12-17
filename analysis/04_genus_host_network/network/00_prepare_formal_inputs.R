#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
RECON <- "PLANTS_R1_ROOT/outputs/stage20_reconstruct/final_R1/results"
MAP <- "PLANTS_R1_ROOT/R1_taxid_review/cluster_acceptance/10_cluster_results_acceptance/results_copy/21_R1_sequence_unit_map.tsv"
OUT <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
A <- "Plant host-supported viruses"; C <- "Viruses with uncertain plant-host status"
std_text <- function(x){z<-as.character(x); z[is.na(z)]<-""; z<-gsub("\r"," ",z,fixed=TRUE); z<-gsub("\n"," ",z,fixed=TRUE); z<-gsub("\t"," ",z,fixed=TRUE); trimws(gsub("[[:space:]]+"," ",z))}
present <- function(x) std_text(x)!=""
collapse_unique <- function(x){z<-sort(unique(std_text(x)[present(x)])); if(!length(z)) "" else paste(z,collapse=";")}
gen_eligible <- function(rank,gen) tolower(std_text(rank)) %in% c("species","genus") & present(gen)
fam_eligible <- function(rank,fam) tolower(std_text(rank)) %in% c("species","genus","family") & present(fam)
seq0 <- fread(file.path(RECON,"20_three_source_sequence_master_R1.tsv"), sep="\t", showProgress=FALSE)
assoc0 <- fread(file.path(RECON,"20_three_source_association_master_R1.tsv"), sep="\t", showProgress=FALSE)
map <- fread(MAP, sep="\t", showProgress=FALSE)
seq <- seq0[virus_biological_category %in% c(A,C)]
assoc <- assoc0[virus_biological_category %in% c(A,C)]
stopifnot(nrow(seq)==74733L, nrow(assoc)==77603L, uniqueN(seq$sequence_id)==74733L,
          uniqueN(assoc[,.(sequence_id,host_taxid)])==77603L, nrow(map)==74733L,
          setequal(seq$sequence_id, map$sequence_id))
# Refresh formal derived unit identities from the accepted D2 sequence-unit map.
apply_units <- function(dt){
  out <- copy(dt); i <- match(out$sequence_id, map$sequence_id)
  out[, vc80_final_id := map$vc80_final_id[i]]
  out[, is_vc80_final_representative := map$is_vc80_final_representative[i]]
  out[, rdrp_operational_cluster_id := map$rdrp_operational_cluster_id[i]]
  out[, arthropod_sequence_supported := as.character(arthropod_sequence_supported)]
  out[, arthropod_evidence_codes := as.character(arthropod_evidence_codes)]
  out[, arthropod_sequence_supported := "PENDING_S2_UPDATE"]
  out[, arthropod_evidence_codes := "PENDING_S2_UPDATE"]
  out[]
}
seq <- apply_units(seq); assoc <- apply_units(assoc)
# Latest formal VC80 QC (corrected diagnostic logic; pass rule unchanged).
seq[, current_ictv_family := fifelse(fam_eligible(virus_ictv_match_rank, virus_family), std_text(virus_family), "")]
seq[, current_ictv_genus := fifelse(gen_eligible(virus_ictv_match_rank, virus_genus), std_text(virus_genus), "")]
vc <- seq[, .(
  member_sequence_n=.N,
  known_nucleic_acid_n=sum(present(virus_type)|present(genome)),
  known_family_n=sum(present(virus_family)),
  virus_family_n=uniqueN(std_text(virus_family)[present(virus_family)]),
  current_ictv_family_n=uniqueN(current_ictv_family[present(current_ictv_family)]),
  current_ictv_genus_n=uniqueN(current_ictv_genus[present(current_ictv_genus)]),
  current_ictv_genus_set=collapse_unique(current_ictv_genus),
  known_taxid_member_n=sum(present(virus_taxid)),
  distinct_virus_taxid_n=uniqueN(std_text(virus_taxid)[present(virus_taxid)])
), by=vc80_final_id]
# Use the locked biology calls shipped with the latest VC80 QC rather than re-deriving
# ambiguous nucleic-acid calls from an incompletely reconstructed derived column.
vc_locked <- fread("PLANTS_R1_ROOT/R1_taxid_review/p0_p1_p2_delivery/12_VC80_biological_QC/tables/01_VC80_internal_consistency_QC.tsv", sep="\t", showProgress=FALSE)
vc <- merge(vc, vc_locked[, .(vc80_final_id, cross_nucleic_acid, cross_virus_family,
                             cross_current_ictv_genus, cross_virus_taxid, vc80_support_qc_pass)],
            by="vc80_final_id", all.x=TRUE)
stopifnot(!anyNA(vc$vc80_support_qc_pass), uniqueN(vc$vc80_final_id)==11247L,
          sum(vc$vc80_support_qc_pass)==11225L, sum(vc$cross_current_ictv_genus)==13L)
setorder(vc, vc80_final_id)
assoc <- merge(assoc, vc[, .(vc80_final_id, vc80_support_qc_pass, cross_current_ictv_genus,
                             cross_virus_family, cross_virus_taxid)], by="vc80_final_id", all.x=TRUE)
qc <- data.table(metric=c("sequence_n","association_n","vc80_raw_n","vc80_qc_pass_n",
                          "vc80_cross_current_genus_diagnostic_n","rdrp65_member_rows",
                          "rdrp65_unit_n"),
                 value=c(nrow(seq),nrow(assoc),nrow(vc),sum(vc$vc80_support_qc_pass),
                         sum(vc$cross_current_ictv_genus),sum(present(assoc$rdrp_operational_cluster_id)),
                         uniqueN(assoc$rdrp_operational_cluster_id[present(assoc$rdrp_operational_cluster_id)])))
fwrite(seq, file.path(OUT,"input/01_formal_D2_sequence_reconstructed.tsv"), sep="\t", quote=FALSE, na="")
fwrite(assoc, file.path(OUT,"input/02_formal_D2_association_reconstructed.tsv"), sep="\t", quote=FALSE, na="")
fwrite(vc, file.path(OUT,"input/03_VC80_latest_QC.tsv"), sep="\t", quote=FALSE, na="")
fwrite(qc, file.path(OUT,"qc/00_input_reconstruction_QC.tsv"), sep="\t", quote=FALSE, na="")
cat("PREP DONE\n"); print(qc)
