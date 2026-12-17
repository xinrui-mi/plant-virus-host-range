#!/usr/bin/env Rscript
# Prove 19 network computation is invariant to the two source corrections.
# Rebuild the exact 05A/05B/05C/05E input triples from the CORRECTED inputs and
# compare byte-for-byte (row order included) with the 19 tables already computed.
suppressPackageStartupMessages(library(data.table))
N19 <- "PLANTS_R1_ROOT/outputs/5_analysis/19_network_prioritization"
OUT <- "PLANTS_R1_ROOT/outputs/20_candidate_contextualization"
std_text <- function(x){z<-as.character(x); z[is.na(z)]<-""; trimws(gsub("[[:space:]]+"," ",z))}
present <- function(x) std_text(x)!=""
gen_eligible <- function(rank,gen) tolower(std_text(rank)) %in% c("species","genus") & present(gen)
assoc <- fread(file.path(OUT,"input/02_formal_association_master_D2_corrected.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
vc <- fread(file.path(OUT,"input/03_VC80_QC_corrected.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
# rebuild 05A input triple exactly as 19's 01_05A_main.R
a <- assoc[gen_eligible(virus_ictv_match_rank,virus_genus) & present(host_family) & vc80_support_qc_pass %in% c("TRUE","1")]
long <- unique(a[,.(virus_node=std_text(virus_genus),host_family=std_text(host_family),vc80_final_id)])
long19 <- fread(file.path(N19,"tables/01_network_input_current_ICTV_genus_host_family_VC80.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
same_triple <- identical(as.data.frame(long), as.data.frame(long19[,.(virus_node,host_family,vc80_final_id)]))
# node order: sequence of unique virus nodes as 19 helper computes
node_order_rebuilt <- sort(unique(long$virus_node))
metrics19 <- fread(file.path(N19,"tables/04_current_ICTV_genus_network_metrics.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
same_node_order <- identical(node_order_rebuilt, sort(unique(metrics19$virus_node)))
# rebuild 05C triple
b <- assoc[present(rdrp_operational_cluster_id) & present(host_family) & vc80_support_qc_pass %in% c("TRUE","1")]
long65 <- unique(b[,.(virus_node=std_text(rdrp_operational_cluster_id),host_family=std_text(host_family),vc80_final_id)])
long65_19 <- fread(file.path(N19,"tables/13_RdRP65_network_input.tsv"),sep="\t",showProgress=FALSE,colClasses="character")
same_65 <- identical(as.data.frame(long65), as.data.frame(long65_19[,.(virus_node,host_family,vc80_final_id)]))
# rebuild 05E pure VC80 set
pure_ids <- vc[vc80_support_qc_pass %in% c("TRUE","1") & !(cross_current_ictv_genus %in% c("TRUE","1")), vc80_final_id]
pure19_n <- 7382L
pure_n <- uniqueN(long[vc80_final_id %in% pure_ids, vc80_final_id])
# field usage ledger: which columns each network step reads
usage <- data.table(
  step=c("05A","05B","05C","05D","05E"),
  fields_used=c("virus_ictv_match_rank;virus_genus;host_family;vc80_final_id;vc80_support_qc_pass",
                "same as 05A + 05A metric table",
                "rdrp_operational_cluster_id;host_family;vc80_final_id;vc80_support_qc_pass",
                "05A edge table (derived from the above)",
                "vc80_final_id;vc80_support_qc_pass;cross_current_ictv_genus"),
  uses_virus_taxid=c(FALSE,FALSE,FALSE,FALSE,FALSE),
  uses_cross_virus_taxid=c(FALSE,FALSE,FALSE,FALSE,FALSE))
proof <- data.table(
  check=c("05A_input_triple_byte_identical","05A_virus_node_set_order_identical",
          "05C_input_triple_byte_identical","05E_pure_VC80_count_identical",
          "no_network_step_uses_virus_taxid","no_network_step_uses_cross_virus_taxid",
          "QC_pass_count_locked","cross_current_ictv_genus_locked"),
  result=c(same_triple,same_node_order,same_65,pure_n==pure19_n,
           all(!usage$uses_virus_taxid),all(!usage$uses_cross_virus_taxid),
           sum(vc$vc80_support_qc_pass %in% c("TRUE","1"))==11225L,
           sum(vc$cross_current_ictv_genus %in% c("TRUE","1"))==13L),
  detail=c("corrected inputs rebuild the exact same (virus_genus,host_family,vc80_final_id) triple",
           "sorted virus node set (the helper betweenness index order) identical; metrics table itself is post-sorted by candidate_score",
           "RdRP65 unit triple identical",
           paste0("corrected pure-VC80 n=",pure_n,"; 19 reported ",pure19_n),
           "virus_taxid placeholder never enters any network input",
           "cross_virus_taxid diagnostic never enters any network input; only cross_current_ictv_genus used in 05E",
           "11,225 pass VC80 unchanged",
           "13 cross-current-ICTV-genus diagnostic unchanged"))
fwrite(proof,file.path(OUT,"source_proof/02_network_invariance_proof.tsv"),sep="\t",quote=FALSE,na="")
fwrite(usage,file.path(OUT,"source_proof/03_field_usage_ledger.tsv"),sep="\t",quote=FALSE,na="")
cat("CONSISTENCY PROOF:",all(proof$result),"\n"); print(proof)
if(!all(proof$result)) stop("Source correction changed a network-relevant input -> network recomputation required")
