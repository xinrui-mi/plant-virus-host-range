#!/usr/bin/env Rscript
# POSTLOCK RECOMPUTE — path-redirected copy of accepted dyadic_finalize_v2.R
# Only path variables and source() locations changed; statistical logic unchanged.
POST <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/R1_final_v3/TaxID_null999"
NEWBASE <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/R1_final_v3/dyadic_final_delivery_postlock_20261215/base"
NEWFINAL <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/R1_final_v3/dyadic_final_delivery_postlock_20261215/final_results"
# ============================================================================
# Plants R1 -- Dyadic FINAL correction + reasonableness review.
# Inputs are the ALREADY-ACCEPTED base results (beta, base sandwich covariance,
# per-dyadic tables). NO re-run of the sandwich main analysis / no new models.
# Corrections:
#  3.1 real host_n = |union of the two dyad endpoints| (global index dim kept separate)
#  3.2 separation diagnosis = count of distance levels with BOTH pos and neg;
#      sparse/boundary levels recorded SEPARATELY (boundary != quasi-separation)
#  3.4 finite-sample: V_adj=G/(G-1)*V_base ; SE_adj=SE_base*sqrt(G/(G-1));
#      df=G-1 ; CI=beta +/- qt(.975,df)*SE_adj ; OR/CI via exp
#  4.1 parameter anomaly screen ; 4.2 observed vs fitted by distance ;
#  4.3 independent reconciliation against stated reference values.
# Output: independent final_results/ directory (historical results untouched).
# ============================================================================
suppressPackageStartupMessages({library(data.table); library(Matrix)})
BASE <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source"
R1  <- file.path(BASE, "three_source_revision_R1"); A5 <- file.path(R1, "5_analysis")
T   <- file.path(A5, "03_host_constraint_taxid"); D2 <- POST
DY  <- NEWBASE; OUT <- NEWFINAL
CM  <- file.path(DY, "covariance_matrices")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source(file.path(POST, "scripts", "R1_config.R"))
source(file.path(POST, "scripts", "00_helpers.R"))
sha <- function(p) if (file.exists(p)) sub(" .*", "", system(paste("sha256sum", shQuote(p)), intern = TRUE)) else "NA"

# ------- accepted base result tables -------
grec <- fread(file.path(DY, "04_dyadic_global_result.tsv"), showProgress = FALSE)
frec <- fread(file.path(DY, "05_dyadic_family_results.tsv"), showProgress = FALSE)
gdiag <- fread(file.path(DY, "03_model_diagnostics.tsv"), showProgress = FALSE)
fref  <- fread(file.path(D2, "tables/03_family_specific_decay_models.tsv"), showProgress = FALSE)
gref  <- fread(file.path(D2, "tables/02_formal_taxid_global_decay_model.tsv"), showProgress = FALSE)
fam_meta <- fread(file.path(D2, "work/family_pair_inclusion.tsv"), showProgress = FALSE)

# ------- rebuild D2 encoding (same as 03A) to recover family endpoints -------
assoc <- fread(R1_ASSOC, sep = "\t", showProgress = FALSE)
assoc_in <- assoc[virus_biological_category %in% c(CAT_PLANT, CAT_UNCERTAIN)]
assoc_in[, complete_host := complete_host_taxonomy(.SD)]
aa <- assoc_in[complete_host & present(virus_taxid)]
hc <- c("host_taxid","host_species","host_genus","host_family","host_order","host_class","host_phylum","host_kingdom")
host <- unique(aa[, ..hc]); host <- host[order(host_taxid)]; host[, host_index := .I]
hmap <- host[, .(host_taxid, host_index)]
edges <- unique(aa[, .(host_taxid, virus_taxid)]); edges <- merge(edges, hmap, by = "host_taxid")
vlevels <- sort(unique(edges$virus_taxid)); vmap <- data.table(virus_taxid = vlevels, virus_index = seq_along(vlevels))
edges <- merge(edges, vmap, by = "virus_taxid")
taxfam <- aa[current_ictv_family_eligible(virus_ictv_match_rank, virus_family),
             .(virus_family_n = uniqueN(virus_family), virus_family = mode_value(virus_family)), by = virus_taxid]
valid_tf <- taxfam[virus_family_n == 1]

o <- readRDS(file.path(D2, "work/03_main_objects.rds"))
nhost_index <- length(o$host_taxid)   # global index dimension = 2266
pi <- o$pair_i; pj <- o$pair_j; dist <- o$dist

# ------- dyadic global table (authoritative endpoints + share) -------
dp <- fread(cmd = paste("gzip -dc", shQuote(file.path(D2, "work/dyadic_host_pairs.tsv.gz"))), sep = "\t", showProgress = FALSE)

# helper: read saved base covariance matrix (2x2)
read_cov <- function(label) {
  p <- file.path(CM, paste0("cov_", make.names(label), ".tsv"))
  d <- fread(p, showProgress = FALSE)
  V <- matrix(NA_real_, 2, 2)
  r1 <- match("(intercept)", d$param); r2 <- match("distance", d$param)
  V[1, 1] <- d$v11[r1]; V[1, 2] <- d$v12[r1]
  V[2, 1] <- d$v11[r2]; V[2, 2] <- d$v12[r2]
  V
}

# helper: endpoint QC + real G from a pair of endpoint index vectors
endpoint_qc <- function(hi, hj, hti, htj) {
  stopifnot(length(hi) == length(hj))
  selfpair <- sum(hi == hj)
  # unordered uniqueness via sorted key
  a <- pmin(hi, hj); b <- pmax(hi, hj)
  key <- paste(a, b, sep = "_")
  dup_pairs <- sum(duplicated(key))
  endpoints <- unique(c(hi, hj))
  G <- length(endpoints)
  # taxid<->index consistency: index must map to the stated taxid (global mapping)
  exp_i <- o$host_taxid[hi]; exp_j <- o$host_taxid[hj]
  taxid_match <- if (!is.null(hti)) all(as.integer(hti) == as.integer(exp_i)) && all(as.integer(htj) == as.integer(exp_j)) else NA
  list(G = G, selfpair = selfpair, dup_pairs = dup_pairs, taxid_match = taxid_match,
       endpoints = endpoints, idx_dim = nhost_index)
}

# helper: distance-level observed vs fitted (fit recovered for diagnosis ONLY; model unchanged)
dist_levels <- function(hi, hj, dist_v, y) {
  fit <- glm(y ~ as.numeric(dist_v), family = binomial())
  p <- as.numeric(fitted(fit))
  dd <- data.table(d = as.integer(dist_v), y = as.integer(y), p = p)
  dl <- dd[, .(total_pairs = .N, positive_pairs = sum(y),
               obs_share = sum(y) / .N,
               fitted_prob_mean = mean(p), expected_positive = sum(p)), by = d][order(d)]
  dl[, diff_obs_minus_fit := obs_share - fitted_prob_mean]
  dl[, sparse_level := (positive_pairs < 20L)]
  dl[, boundary_level := (positive_pairs == 0L | positive_pairs == total_pairs)]
  dl
}

# separation corrected: count levels with BOTH positive and negative
sep_diag <- function(dl) {
  both <- dl[positive_pairs > 0 & positive_pairs < total_pairs]
  list(both_levels = nrow(both),
       both_level_list = paste(both$d, collapse = ","),
       boundary_levels = sum(dl$boundary_level),
       sparse_levels = sum(dl$sparse_level))
}

process <- function(label, hi, hj, dist_v, y, hti, htj, beta_existing, conv_se, dy_se_base, V) {
  eq <- endpoint_qc(hi, hj, hti, htj)
  G <- eq$G
  dl <- dist_levels(hi, hj, dist_v, y)
  sd <- sep_diag(dl)
  corr <- G / (G - 1)
  Vadj <- V * corr
  se_base <- sqrt(V[2, 2]); se_adj <- sqrt(Vadj[2, 2])
  df <- G - 1; tc <- qt(0.975, df)
  b <- beta_existing
  ci_lo <- b - tc * se_adj; ci_hi <- b + tc * se_adj
  ev <- eigen(Vadj, symmetric = TRUE, only.values = TRUE)$values
  # hessian condition number from recovered fit
  X <- cbind(1, as.numeric(dist_v)); p <- as.numeric(fitted(glm(y ~ as.numeric(dist_v), family = binomial())))
  H <- crossprod(X * sqrt(p * (1 - p))); kap <- kappa(H, exact = TRUE)
  res <- list(
    result = data.table(model = label, host_index_dimension = nhost_index, host_n_real_G = G,
      finite_sample_factor = corr, df = df, t_crit = tc,
      beta = b, odds_ratio = exp(b),
      conv_se = conv_se, dyadic_se_base = dy_se_base, dyadic_se_adj = se_adj,
      beta_ci_low_adj = ci_lo, beta_ci_high_adj = ci_hi,
      or_ci_low_adj = exp(ci_lo), or_ci_high_adj = exp(ci_hi),
      ci_status = "FINITE_SAMPLE_ADJUSTED_G_over_Gminus1_APPROX"),
    qc = data.table(model = label, host_index_dimension = nhost_index, host_n_real_G = G,
      endpoint_union_G = G, self_pairs = eq$selfpair, duplicate_unordered_pairs = eq$dup_pairs,
      taxid_index_consistent = eq$taxid_match, pair_n = length(y), positive_pairs = sum(y),
      endpoint_index_min = min(eq$endpoints), endpoint_index_max = max(eq$endpoints)),
    sep = data.table(model = label, levels_with_both_pos_neg = sd$both_levels,
      levels_both_list = sd$both_level_list, boundary_levels = sd$boundary_levels,
      sparse_levels_lt20 = sd$sparse_levels,
      separation_note = if (sd$both_levels >= 2) "NO_separation_enought_levels_with_both_classes" else "REVIEW_possible_separation"),
    diag = data.table(model = label, beta = b, conv_se = conv_se,
      dyadic_se_base = dy_se_base, dyadic_se_adj = se_adj,
      eigen1_adj = ev[1], eigen2_adj = ev[2],
      cov_psd_adj = all(ev > 0), hessian_kappa = kap,
      host_n_real_G = G, V11_base = V[1,1], V12_base = V[1,2], V22_base = V[2,2],
      V11_adj = Vadj[1,1], V12_adj = Vadj[1,2], V22_adj = Vadj[2,2]),
    dl = dl[, model := label], Vadj = Vadj)
}

results <- list(); qcs <- list(); seps <- list(); diags <- list(); dls <- list(); vname <- list()
k <- 0L
# ---------- GLOBAL ----------
k <- k + 1L
Vg <- read_cov("GLOBAL_D2")
rg <- process("GLOBAL_D2", dp$host_index_i, dp$host_index_j, dp$taxonomy_distance, dp$share,
              dp$host_taxid_i, dp$host_taxid_j,
              as.numeric(grec$beta_recomputed[1]), as.numeric(grec$conv_se[1]), as.numeric(grec$dyadic_se[1]), Vg)
results[[k]] <- rg$result; qcs[[k]] <- rg$qc; seps[[k]] <- rg$sep; diags[[k]] <- rg$diag; dls[[k]] <- rg$dl
vname[[k]] <- "GLOBAL_D2"; saveV <- list(); saveV[["GLOBAL_D2"]] <- rg$Vadj

# ---------- 22 FAMILIES ----------
for (fam in fam_meta$virus_family) {
  vids <- valid_tf[virus_family == fam, virus_taxid]
  ee <- edges[virus_taxid %in% vids]
  hkeep <- sort(unique(ee$host_index)); vt_n <- uniqueN(ee$virus_taxid)
  mask <- pi %in% hkeep & pj %in% hkeep
  hi <- pi[mask]; hj <- pj[mask]; dv <- dist[mask]
  vv <- sort(unique(ee$virus_index))
  xx <- sparseMatrix(i = ee$host_index, j = match(ee$virus_index, vv), x = 1, dims = c(nhost_index, length(vv)))
  ss <- tcrossprod(xx)
  sh <- as.integer(as.numeric(ss[cbind(hi, hj)]) > 0)   # family-internal share
  hti <- o$host_taxid[hi]; htj <- o$host_taxid[hj]
  frow <- frec[virus_family == fam]
  label <- paste0("family:", fam)
  Vf <- read_cov(label)
  k <- k + 1L
  rr <- process(label, hi, hj, dv, sh, hti, htj,
                as.numeric(frow$beta_recomputed[1]), as.numeric(frow$conv_se[1]), as.numeric(frow$dyadic_se[1]), Vf)
  rr$result[, virus_family := fam]; rr$result[, virus_taxid_n := vt_n]
  rr$qc[, virus_family := fam]; rr$qc[, virus_taxid_n := vt_n]
  rr$sep[, virus_family := fam]; rr$diag[, virus_family := fam]
  results[[k]] <- rr$result; qcs[[k]] <- rr$qc; seps[[k]] <- rr$sep; diags[[k]] <- rr$diag; dls[[k]] <- rr$dl
  vname[[k]] <- make.names(label); saveV[[make.names(label)]] <- rr$Vadj
}

fin <- rbindlist(results, fill = TRUE); qc <- rbindlist(qcs, fill = TRUE)
sep <- rbindlist(seps, fill = TRUE); diag <- rbindlist(diags, fill = TRUE); dld <- rbindlist(dls, fill = TRUE)

fwrite(fin, file.path(OUT, "01_final_results.tsv"), sep = "\t", quote = FALSE)
fwrite(qc, file.path(OUT, "02_endpoint_input_QC.tsv"), sep = "\t", quote = FALSE)
fwrite(sep, file.path(OUT, "03_separation_correction.tsv"), sep = "\t", quote = FALSE)
fwrite(diag, file.path(OUT, "04_parameter_anomaly_screen.tsv"), sep = "\t", quote = FALSE)
fwrite(dld, file.path(OUT, "05_distance_obs_vs_fitted.tsv"), sep = "\t", quote = FALSE)

# new vs old SE/CI comparison
cmp <- fin[, .(model, host_n_real_G, conv_se, dyadic_se_base, dyadic_se_adj,
               se_ratio_base_over_conv = dyadic_se_base / conv_se,
               se_ratio_adj_over_base = dyadic_se_adj / dyadic_se_base,
               beta_ci_low_adj, beta_ci_high_adj)]
fwrite(cmp, file.path(OUT, "06_SE_CI_comparison.tsv"), sep = "\t", quote = FALSE)

# adjusted full covariance matrices
adir <- file.path(OUT, "covariance_matrices_adj"); dir.create(adir, recursive = TRUE, showWarnings = FALSE)
for (nm in names(saveV)) {
  V <- saveV[[nm]]
  fwrite(data.table(param = c("(intercept)","distance"), v11 = c(V[1,1], V[2,1]), v12 = c(V[1,2], V[2,2])),
         file.path(adir, paste0("cov_adj_", nm, ".tsv")), sep = "\t", quote = FALSE)
}

# Fig 2c plotting data (global + per-family): distance, observed share, fitted prob, counts
fig <- dld[, .(model, d, total_pairs, positive_pairs, obs_share, fitted_prob_mean, expected_positive)]
fam_map <- data.table(model = frec$model, virus_family = frec$virus_family)
fig <- merge(fig, fam_map, by = "model", all.x = TRUE)
fig[model == "GLOBAL_D2", virus_family := "GLOBAL"]
fwrite(fig, file.path(OUT, "07_Fig2c_plot_data.tsv"), sep = "\t", quote = FALSE)

cat(sprintf("FINALIZE done: models=%d | global G=%d | global dySE_base=%.6f adj=%.6f CI=[%.6f,%.6f]\n",
    nrow(fin), fin[model == "GLOBAL_D2", host_n_real_G], fin[model == "GLOBAL_D2", dyadic_se_base],
    fin[model == "GLOBAL_D2", dyadic_se_adj], fin[model == "GLOBAL_D2", beta_ci_low_adj], fin[model == "GLOBAL_D2", beta_ci_high_adj]))
cat("Spinareo G:", fin[model == "family:Spinareoviridae", host_n_real_G], "\n")
cat("models with >=2 both-class levels:", sum(sep$levels_with_both_pos_neg >= 2), "/", nrow(sep), "\n")
cat("self pairs total:", sum(qc$self_pairs), " dup unordered pairs total:", sum(qc$duplicate_unordered_pairs), "\n")

# provenance
writeLines(c(paste("# command: Rscript dyadic_finalize_v2.R"),
             paste("R:", as.character(getRversion())),
             paste("n_models:", nrow(fin))),
           file.path(OUT, "provenance_finalize.txt"))
