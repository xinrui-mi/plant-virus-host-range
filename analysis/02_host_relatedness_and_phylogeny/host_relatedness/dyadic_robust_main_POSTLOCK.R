#!/usr/bin/env Rscript
# POSTLOCK RECOMPUTE — path-redirected copy of accepted dyadic_robust_main.R
# Only path variables and source() locations changed; statistical logic unchanged.
POST <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/R1_final_v3/TaxID_null999"
NEWBASE <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source/three_source_revision_R1/5_analysis/R1_final_v3/dyadic_final_delivery_postlock_20261215/base"
# ============================================================================
# Plants R1 -- Dyadic score-based sandwich robust variance for the D2 TaxID
# distance-decay models (1 global + 22 family-stratified), in response to
# Reviewer 1 Major Comment 3. Model definition / sets / distance / family
# eligibility are UNCHANGED. No GLMM / bootstrap / Firth added.
#
# Estimator (unordered host pairs, x=[1, taxonomy_distance]):
#   s_ij = x_ij*(y_ij - p_ij)
#   U_i  = sum over all dyads incident to host i of s_ij  (both endpoints are in
#          the same host-identity set -> use host-level aggregation, NOT the
#          ordinary two-way host_i/host_j cluster sandwich)
#   M    = sum_i U_i U_i' - sum_ij s_ij s_ij'
#   H    = sum_ij p_ij(1-p_ij) x_ij x_ij'
#   V    = H^-1 M H^-1 ; dyadic SE = sqrt(diag(V))[distance]
# Low memory: sparse incidence A (host x dyad), never an (ndyad x ndyad) matrix.
# Base uncorrected estimator only: no finite-sample correction, no truncation of
# negative variance, no PSD repair.
# ============================================================================
suppressPackageStartupMessages({library(data.table); library(Matrix)})
BASE <- "HPC_ROOT/project/biye/0_newstart/0_rawseq/final_three_source"
R1  <- file.path(BASE, "three_source_revision_R1")
A5  <- file.path(R1, "5_analysis")
T   <- file.path(A5, "03_host_constraint_taxid")
D2  <- POST
OUT <- NEWBASE
CM  <- file.path(OUT, "covariance_matrices")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE); dir.create(CM, recursive=TRUE, showWarnings=FALSE)
source(file.path(POST, "scripts", "R1_config.R"))
source(file.path(POST, "scripts", "00_helpers.R"))
CI_STATUS <- "PROVISIONAL_DYADIC_BASE_no_finite_sample_correction"

sha <- function(p) if (file.exists(p)) sub(" .*","",system(paste("sha256sum",shQuote(p)),intern=TRUE)) else "NA"

# ---- rebuild D2 edge/virus/family encoding EXACTLY as 03A (for family share) --
assoc <- fread(R1_ASSOC, sep="\t", showProgress=FALSE)  # same as 03A: numeric taxid
assoc_in <- assoc[virus_biological_category %in% c(CAT_PLANT, CAT_UNCERTAIN)]
assoc_in[, complete_host := complete_host_taxonomy(.SD)]
a <- assoc_in[complete_host & present(virus_taxid)]
host_cols <- c("host_taxid","host_species","host_genus","host_family","host_order","host_class","host_phylum","host_kingdom")
host <- unique(a[, ..host_cols]); host <- host[order(host_taxid)]; host[, host_index := .I]
hmap <- host[, .(host_taxid, host_index)]
edges <- unique(a[, .(host_taxid, virus_taxid)])
edges <- merge(edges, hmap, by="host_taxid")
vlevels <- sort(unique(edges$virus_taxid))
vmap <- data.table(virus_taxid=vlevels, virus_index=seq_along(vlevels))
edges <- merge(edges, vmap, by="virus_taxid")
taxfam <- a[current_ictv_family_eligible(virus_ictv_match_rank, virus_family),
            .(virus_family_n=uniqueN(virus_family), virus_family=mode_value(virus_family)), by=virus_taxid]
valid_tf <- taxfam[virus_family_n == 1]

o <- readRDS(file.path(D2, "work/03_main_objects.rds"))
fe <- o$formal_edges
es <- edges[, .(host_index, virus_index)]; fes <- copy(fe); setkey(es, host_index, virus_index); setkey(fes, host_index, virus_index)
enc_ok <- (nrow(es)==nrow(fes)) && identical(es, fes)
cat("edge encoding rebuild identical to 03A formal_edges:", enc_ok, "\n")
stopifnot(enc_ok, nrow(host)==length(o$host_taxid))

# ---- reference beta tables ----
gref <- fread(file.path(D2,"tables/02_formal_taxid_global_decay_model.tsv"), showProgress=FALSE)
fref <- fread(file.path(D2,"tables/03_family_specific_decay_models.tsv"), showProgress=FALSE)
beta_gold_g <- as.numeric(gref$beta[1])

# ---- per-dyad logistic fit + diagnostics + dyadic sandwich ------------------
run_model <- function(label, hi, hj, dist, y, nh, beta_existing) {
  stopifnot(length(hi)==length(hj), length(hi)==length(dist), length(hi)==length(y))
  stopifnot(!any(hi==hj))
  X <- cbind("(intercept)"=1, distance=as.numeric(dist))
  wm <- character()
  fit <- withCallingHandlers(
    glm(y ~ as.numeric(dist), family=binomial()),
    warning=function(w){ wm <<- c(wm, conditionMessage(w)); invokeRestart("muffleWarning") })
  conv <- isTRUE(fit$converged)
  cc <- tryCatch(summary(fit)$coefficients, error=function(e) NULL)
  b <- if (!is.null(cc) && "as.numeric(dist)" %in% rownames(cc)) cc["as.numeric(dist)","Estimate"] else NA_real_
  se_conv <- if (!is.null(cc) && "as.numeric(dist)" %in% rownames(cc)) cc["as.numeric(dist)","Std. Error"] else NA_real_
  p <- as.numeric(fitted(fit))
  # design rank & Hessian invertibility
  qrank <- qr(X)$rank
  w <- p*(1-p)
  H <- crossprod(X*sqrt(w))
  hinv <- tryCatch(solve(H), error=function(e) NULL)
  hinv_ok <- !is.null(hinv)
  # dyadic meat via sparse host incidence
  nd <- length(y)
  A <- sparseMatrix(i=c(hi,hj), j=c(seq_len(nd),seq_len(nd)), x=1, dims=c(nh, nd))
  s <- X*as.numeric(y-p)
  U <- as.matrix(A %*% s)
  M <- crossprod(U) - crossprod(s)
  V <- if (hinv_ok) hinv %*% M %*% hinv else matrix(NA_real_,2,2)
  ev <- if (hinv_ok && all(is.finite(V))) eigen(V, symmetric=TRUE, only.values=TRUE)$values else c(NA_real_,NA_real_)
  dy_se <- if (hinv_ok && all(is.finite(V))) sqrt(diag(V))[2] else NA_real_
  # diagnostics: per-distance pos/total, separation
  dd <- data.table(d=as.numeric(dist), y=as.integer(y))
  pdt <- dd[, .(pos=sum(y), total=.N), by=d][order(d)]
  dist_str <- paste(sprintf("%d:%d/%d", pdt$d, pdt$pos, pdt$total), collapse=";")
  boundary <- any(pdt$pos==0 | pdt$pos==pdt$total)
  sep_risk <- if (boundary) "boundary_distance_levels_present" else "none_detected"
  coef_ok <- is.finite(b) && is.finite(se_conv) && is.finite(dy_se)
  agree <- is.finite(b) && is.finite(beta_existing) && abs(b-beta_existing) < 1e-5
  # save full covariance matrix
  vd <- data.table(param=c("(intercept)","distance"), v11=c(V[1,1],V[2,1]), v12=c(V[1,2],V[2,2]))
  fwrite(vd, file.path(CM, paste0("cov_", make.names(label), ".tsv")), sep="\t", quote=FALSE)
  rec <- data.table(model=label, host_n=nh, pair_n=nd, positive_pairs=sum(y),
                    beta_recomputed=b, beta_existing=beta_existing, beta_agree=agree,
                    conv_se=se_conv, dyadic_se=dy_se,
                    beta_ci_low=b-1.96*dy_se, beta_ci_high=b+1.96*dy_se,
                    odds_ratio=exp(b), or_ci_low=exp(b-1.96*dy_se), or_ci_high=exp(b+1.96*dy_se),
                    ci_status=CI_STATUS)
  diag <- data.table(model=label, converged=conv, glm_warnings=paste(wm,collapse=" | "),
                     n_warnings=length(wm), coef_finite=is.finite(b), conv_se_finite=is.finite(se_conv),
                     dyadic_se_finite=is.finite(dy_se), design_rank=qrank, design_cols=ncol(X),
                     hessian_invertible=hinv_ok, hessian_kappa=if(hinv_ok) kappa(H, exact=TRUE) else NA_real_,
                     per_distance_pos_total=dist_str, separation_risk=sep_risk,
                     boundary_distance_levels=boundary, max_abs_beta=abs(b),
                     eigen1=ev[1], eigen2=ev[2], covariance_psd=all(is.finite(ev))&&all(ev>0),
                     cov_symmetric=all(is.finite(V))&&max(abs(V-t(V)))<1e-10,
                     cov_diag=(if(all(is.finite(V))) paste(round(diag(V),8),collapse=",") else "NA"))
  list(rec=rec, diag=diag, V=V)
}

# ---- 1) GLOBAL model (from audited dyadic table) ---------------------------
dp <- fread(cmd=paste("gzip -dc", shQuote(file.path(D2,"work/dyadic_host_pairs.tsv.gz"))), sep="\t", showProgress=FALSE)
stopifnot(nrow(dp)==length(o$pair_i))
stopifnot(identical(as.integer(dp$host_taxid_i), as.integer(o$host_taxid[o$pair_i])))
stopifnot(identical(as.integer(dp$taxonomy_distance), as.integer(o$dist)))
stopifnot(identical(as.integer(dp$share), as.integer(o$share)))
nh <- length(o$host_taxid)
g <- run_model("GLOBAL_D2", dp$host_index_i, dp$host_index_j, dp$taxonomy_distance, dp$share, nh, beta_gold_g)
fwrite(g$rec, file.path(OUT,"04_dyadic_global_result.tsv"), sep="\t", quote=FALSE)

# ---- 2) 22 FAMILY models: rebuild family-internal share per 03A -------------
fam_meta <- fread(file.path(D2,"work/family_pair_inclusion.tsv"), showProgress=FALSE)
pi <- o$pair_i; pj <- o$pair_j; dist <- o$dist; nhost <- length(o$host_taxid)
recs <- list(); diags <- list(); fi <- 0L
for (fam in fam_meta$virus_family) {
  vids <- valid_tf[virus_family==fam, virus_taxid]
  ee <- edges[virus_taxid %in% vids]
  hkeep <- sort(unique(ee$host_index)); vt_n <- uniqueN(ee$virus_taxid)
  mask <- pi %in% hkeep & pj %in% hkeep
  vv <- sort(unique(ee$virus_index))
  xx <- sparseMatrix(i=ee$host_index, j=match(ee$virus_index,vv), x=1, dims=c(nhost,length(vv)))
  ss <- tcrossprod(xx)
  sh <- as.integer(as.numeric(ss[cbind(pi[mask], pj[mask])]) > 0)   # FAMILY-INTERNAL share
  stopifnot(length(sh)==sum(mask), !any(is.na(sh)))
  frow <- fref[virus_family==fam]
  be <- if (nrow(frow)) as.numeric(frow$beta[1]) else NA_real_
  fi <- fi+1L
  r <- run_model(paste0("family:",fam), pi[mask], pj[mask], dist[mask], sh, nhost, be)
  r$rec[, virus_family := fam]
  r$rec[, virus_taxid_n := vt_n]
  r$diag[, virus_family := fam]
  r$diag[, share_source := "family_internal_recomputed_03A_not_global"]
  recs[[fi]] <- r$rec; diags[[fi]] <- r$diag
}
frec <- rbindlist(recs); fwrite(frec, file.path(OUT,"05_dyadic_family_results.tsv"), sep="\t", quote=FALSE)
gdiag <- copy(g$diag); gdiag[, virus_family := "GLOBAL"]; gdiag[, share_source := "global_dyadic_table"]
alld <- rbindlist(c(list(gdiag), diags)); fwrite(alld, file.path(OUT,"03_model_diagnostics.tsv"), sep="\t", quote=FALSE)

# ---- 2b) input reconciliation table ----------------------------------------
grec2 <- g$rec[, .(model, host_n, pair_n, positive_pairs, beta_recomputed, beta_existing, beta_agree)]
frec2 <- frec[, .(model, host_n, pair_n, positive_pairs, beta_recomputed, beta_existing, beta_agree, virus_family, virus_taxid_n)]
rec_all <- rbind(grec2[, analysis_set:="D2_main"][, virus_family:="GLOBAL"][, virus_taxid_n:=NA_integer_],
                 frec2[, analysis_set:="D2_main"])
setcolorder(rec_all, c("analysis_set","model","virus_family","virus_taxid_n","host_n","pair_n","positive_pairs","beta_recomputed","beta_existing","beta_agree"))
fwrite(rec_all, file.path(OUT,"02_model_input_reconciliation.tsv"), sep="\t", quote=FALSE)

# ---- 6) covariance diagnostics ----------------------------------------------
cvg <- alld[, .(model, converged, hessian_kappa, eigen1, eigen2, covariance_psd, cov_symmetric, cov_diag, dyadic_se_finite)]
fwrite(cvg, file.path(OUT,"06_covariance_diagnostics.tsv"), sep="\t", quote=FALSE)

n_agree <- sum(rec_all$beta_agree, na.rm=TRUE)
cat(sprintf("\nDONE | global_beta=%.6f | family models=%d | beta_agree=%d/%d | global_dySE=%.6f\n",
            g$rec$beta_recomputed, nrow(frec), n_agree, nrow(rec_all), g$rec$dyadic_se))
cat("edge encoding ok:", enc_ok, "| global beta gold:", beta_gold_g, "\n")
