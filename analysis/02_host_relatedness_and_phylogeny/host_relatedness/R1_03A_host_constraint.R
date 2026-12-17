# ============================================================================
# R1 TaxID host-constraint MAIN analysis (formal NCBI Virus TaxID branch only)
# Based on frozen 03A_host_constraint_main.R with the RdRP65 branch REMOVED.
# Produces per-distance sharing summaries, global/family decay models, QC, and
# a dyadic-level host-pair table for a future dyadic-robust variance extension.
# Usage:
#   Rscript R1_03A_host_constraint.R <DATASET> <OUTDIR>
#   DATASET in {D0_repro, D2_main, D3_main, ABxC_control}
# ============================================================================
suppressPackageStartupMessages({library(data.table); library(Matrix)})
args <- commandArgs(trailingOnly = TRUE)
DATASET <- args[1]; OUTDIR <- args[2]
if (is.na(DATASET) || is.na(OUTDIR)) stop("usage: R1_03A_host_constraint.R <DATASET> <OUTDIR>")

SCRIPTS <- Sys.getenv("R1_SCRIPTS",
  unset = "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/03_host_constraint_taxid/scripts")
source(file.path(SCRIPTS, "R1_config.R"))
source(file.path(SCRIPTS, "00_helpers.R"))

dir.create(file.path(OUTDIR, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTDIR, "work"), recursive = TRUE, showWarnings = FALSE)

# ---- Load the correct input and apply the analysis-set filter ----------------
assoc <- fread(
  switch(DATASET,
    D0_repro     = D0_ASSOC,
    D2_main      = R1_ASSOC,
    D3_main      = R1_ASSOC,
    ABxC_control = R1_CORRECTED,
    stop("unknown DATASET: ", DATASET)),
  sep = "\t", showProgress = FALSE)

if (DATASET == "D0_repro") {
  set_label <- "D0_submission_all"
  assoc_in <- assoc
} else {
  keep <- switch(DATASET,
    D2_main      = assoc$virus_biological_category %in% c(CAT_PLANT, CAT_UNCERTAIN),
    D3_main      = assoc$virus_biological_category == CAT_PLANT,
    ABxC_control = assoc$virus_biological_category != CAT_SATELLITE,
    stop("unknown"))
  set_label <- DATASET
  assoc_in <- assoc[keep]
}
setinfo <- data.table(
  dataset = set_label,
  input_rows_total = nrow(assoc),
  rows_after_set_filter = nrow(assoc_in),
  unique_sequences = uniqueN(assoc_in$sequence_id))
fwrite(setinfo, file.path(OUTDIR, "qc", "00_analysis_set.tsv"), sep = "\t", na = "", quote = FALSE)

# ---- Formal TaxID branch (identical definitions to frozen 03A) ---------------
assoc_in[, complete_host := complete_host_taxonomy(.SD)]
a <- assoc_in[complete_host & present(virus_taxid)]

host_cols <- c("host_taxid", "host_species", "host_genus", "host_family",
               "host_order", "host_class", "host_phylum", "host_kingdom")
host <- unique(a[, ..host_cols])
conf <- host[, .N, by = host_taxid][N > 1]
if (nrow(conf)) stop("Host taxid taxonomy conflict after Stage20 harmonization")
host <- host[order(host_taxid)]; host[, host_index := .I]
hmap <- host[, .(host_taxid, host_index)]

edges <- unique(a[, .(host_taxid, virus_taxid)])
edges <- merge(edges, hmap, by = "host_taxid")
vlevels <- sort(unique(edges$virus_taxid))
vmap <- data.table(virus_taxid = vlevels, virus_index = seq_along(vlevels))
edges <- merge(edges, vmap, by = "virus_taxid")
if (nrow(host) < 50 || nrow(edges) < 100) stop("formal taxid network unexpectedly small")

ij <- combn(seq_len(nrow(host)), 2L)
pair_i <- ij[1, ]; pair_j <- ij[2, ]
dist <- host_distance_vectors(host, pair_i, pair_j)
if (any(is.na(dist))) stop("NA taxonomy distance despite complete host taxonomy")

X <- sparseMatrix(i = edges$host_index, j = edges$virus_index, x = 1,
                  dims = c(nrow(host), length(vlevels)))
S <- tcrossprod(X)
shared_n <- as.numeric(S[cbind(pair_i, pair_j)])
share <- as.integer(shared_n > 0)

pair_level <- data.table(
  host_taxid_i = host$host_taxid[pair_i],
  host_taxid_j = host$host_taxid[pair_j],
  host_index_i = pair_i, host_index_j = pair_j,
  taxonomy_distance = dist, share = share, shared_n = shared_n)
fwrite(pair_level, file.path(OUTDIR, "work", "dyadic_host_pairs.tsv.gz"),
       sep = "\t", na = "", quote = FALSE)

pair_summary <- data.table(
  taxonomy_distance = dist, share = share, shared_n = shared_n)[
  , .(total_pairs = .N, positive_pairs = sum(share),
      sharing_probability = mean(share), mean_shared_virus_taxid = mean(shared_n)),
  by = taxonomy_distance][order(taxonomy_distance)]
fwrite(pair_summary, file.path(OUTDIR, "tables", "01_formal_taxid_host_sharing_by_distance.tsv"),
       sep = "\t", na = "", quote = FALSE)

obs <- fit_binomial_aggregated(pair_summary, "formal_NCBI_Virus_TaxID")
obs[, ci_status := CI_STATUS]
fwrite(obs, file.path(OUTDIR, "tables", "02_formal_taxid_global_decay_model.tsv"),
       sep = "\t", na = "", quote = FALSE)

# ---- Family-specific slopes (same eligibility/definition as frozen 03A) -----
taxfam <- a[current_ictv_family_eligible(virus_ictv_match_rank, virus_family),
            .(virus_family_n = uniqueN(virus_family),
              virus_family = mode_value(virus_family)), by = virus_taxid]
valid_tf <- taxfam[virus_family_n == 1]
family_res <- list(); fi <- 0L
fam_range <- list()   # host-pair inclusion range per family (for dyadic use)
for (fam in sort(unique(valid_tf$virus_family))) {
  vids <- valid_tf[virus_family == fam, virus_taxid]
  ee <- edges[virus_taxid %in% vids]
  hkeep <- sort(unique(ee$host_index)); vt_n <- uniqueN(ee$virus_taxid)
  if (vt_n < 10L || length(hkeep) < 20L) next
  mask <- pair_i %in% hkeep & pair_j %in% hkeep
  if (sum(mask) < 100L) next
  vv <- sort(unique(ee$virus_index))
  xx <- sparseMatrix(i = ee$host_index, j = match(ee$virus_index, vv), x = 1,
                     dims = c(nrow(host), length(vv)))
  ss <- tcrossprod(xx)
  sh <- as.integer(as.numeric(ss[cbind(pair_i[mask], pair_j[mask])]) > 0)
  sm <- data.table(taxonomy_distance = dist[mask], share = sh)[
    , .(total_pairs = .N, positive_pairs = sum(share)), by = taxonomy_distance]
  if (sum(sm$positive_pairs) < 20L) next
  fi <- fi + 1L
  z <- fit_binomial_aggregated(sm, paste0("family:", fam))
  z[, `:=`(virus_family = fam, virus_taxid_n = vt_n,
           host_taxid_n = length(hkeep), ci_status = CI_STATUS)]
  family_res[[fi]] <- z
  fam_range[[fam]] <- data.table(
    virus_family = fam,
    included_host_index = paste(hkeep, collapse = ","),
    pair_mask_n = sum(mask))
}
family_res <- rbindlist(family_res, fill = TRUE)
fwrite(family_res, file.path(OUTDIR, "tables", "03_family_specific_decay_models.tsv"),
       sep = "\t", na = "", quote = FALSE)
if (length(fam_range)) {
  fwrite(rbindlist(fam_range), file.path(OUTDIR, "work", "family_pair_inclusion.tsv"),
         sep = "\t", na = "", quote = FALSE)
}

# ---- Save compact objects for null/sensitivity (TaxID only, no RdRP) ---------
obj <- list(
  dataset = set_label, host = host,
  host_taxid = host$host_taxid, pair_i = pair_i, pair_j = pair_j,
  dist = dist, share = share, shared_n = shared_n,
  formal_edges = edges[, .(host_index, virus_index)],
  formal_nvirus = length(vlevels), formal_observed = obs)
saveRDS(obj, file.path(OUTDIR, "work", "03_main_objects.rds"), compress = TRUE)

filter_qc <- data.table(
  metric = c("dataset", "association_rows_total", "rows_after_set_filter",
             "association_rows_complete_host_and_formal_taxid",
             "host_taxid_n", "formal_virus_taxid_n", "formal_edges_n",
             "host_pairs_n", "family_slope_n"),
  value = c(set_label, nrow(assoc), nrow(assoc_in), nrow(a),
            nrow(host), length(vlevels), nrow(edges), length(pair_i),
            nrow(family_res)))
fwrite(filter_qc, file.path(OUTDIR, "qc", "01_Fig3_main_QC.tsv"),
       sep = "\t", na = "", quote = FALSE)
cat(sprintf("R1-03A %s PASS | host_taxid=%d pairs=%d edges=%d virus_taxid=%d beta=%.6f families=%d\n",
            set_label, nrow(host), length(pair_i), nrow(edges), length(vlevels),
            obs$beta[1], nrow(family_res)))
print(filter_qc)
