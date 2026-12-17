#!/usr/bin/env Rscript
# Figure 2 (Plants R1 preview) -- build per-panel plotting data.
# READ-ONLY with respect to all authoritative source tables: this script only
# reads the copied snapshots in ../data/source and writes tidy plotting tables
# into ../data/plot. No statistic is recomputed; no source file is modified.

suppressPackageStartupMessages({ library(data.table) })

# Derive root robustly from the script location.
.args <- commandArgs(trailingOnly = FALSE)
SCRIPT <- normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)[1]]), winslash = "/")
ROOT   <- normalizePath(dirname(SCRIPT), winslash = "/")  # figures/fig2 (data lives here)
SRC    <- file.path(ROOT, "data", "source")
PLOT   <- file.path(ROOT, "data", "plot")
dir.create(PLOT, recursive = TRUE, showWarnings = FALSE)

rd <- function(f) fread(file.path(SRC, f), sep = "\t", header = TRUE, data.table = TRUE, showProgress = FALSE)

distance_level_map <- c(
  "0" = "Same species", "1" = "Same genus", "2" = "Same family",
  "3" = "Same order", "4" = "Same class", "5" = "Same phylum",
  "6" = "Same kingdom"
)

# ---- Panel A: global host taxonomic distance decay (TaxID only) -----------
a <- rd("A_taxid_sharing_by_distance.tsv")
stopifnot(all(sort(a$taxonomy_distance) == 0:6))
A <- data.table(
  distance      = as.integer(a$taxonomy_distance),
  distance_label = factor(as.character(a$taxonomy_distance),
                          levels = names(distance_level_map),
                          labels = unname(distance_level_map)),
  total_pairs   = as.numeric(a$total_pairs),
  positive_pairs = as.numeric(a$positive_pairs),
  probability   = as.numeric(a$sharing_probability)
)
A <- A[order(distance)]
fwrite(A, file.path(PLOT, "panel_A_plot_data.tsv"), sep = "\t")

# ---- Panel B: observed beta + 999 degree-preserving null betas ------------
obs <- rd("B_observed_dyadic_global.tsv")
# Authoritative observed beta = post-lock GLOBAL_D2 (-1.2133983684).
# Column 'beta_existing' is the formally reported value; 'beta_recomputed' is
# the independent recomputation (they agree, beta_agree = TRUE).
obs_beta <- as.numeric(obs$beta_existing[1])
stopifnot(isTRUE(as.logical(obs$beta_agree[1])))
stopifnot(abs(obs_beta - (-1.2133983684)) < 1e-8)  # GLOBAL_D2 post-lock canonical
bnull <- rd("B_null999_beta_reported.tsv")
B <- data.table(beta = as.numeric(bnull$beta_reported))
B <- B[is.finite(beta)]
stopifnot(nrow(B) == 999L)
bsum <- rd("B_null999_summary.tsv")
attr(B, "observed_beta")   <- obs_beta
attr(B, "empirical_p")     <- as.numeric(bsum$value[bsum$metric == "empirical_p_recomputed"])
stopifnot(abs(as.numeric(bsum$value[bsum$metric == "observed_beta"]) - obs_beta) < 1e-6)
# Persist observed beta / empirical P alongside the 999 values for the plot script.
Bout <- data.table(row_id = seq_len(nrow(B)), beta = B$beta)
fwrite(Bout, file.path(PLOT, "panel_B_plot_data.tsv"), sep = "\t")
writeLines(
  c("metric\tvalue",
    paste0("observed_beta\t", format(obs_beta, digits = 15)),
    paste0("empirical_p\t", format(attr(B, "empirical_p"), digits = 6)),
    paste0("n_iterations\t", nrow(B)),
    paste0("null_beta_median\t", format(median(B$beta), digits = 15))),
  file.path(PLOT, "panel_B_stats.tsv")
)

# ---- Panel C: family-specific dyadic-robust beta forest (22 families) -----
c0 <- rd("C_dyadic_family_FSCORR.tsv")
setorder(c0, beta)
beta_families <- as.character(c0$virus_family)
stopifnot(length(beta_families) == 22L)

# Families in Panel D (final E1 table) -- defines filled vs open symbols.
d0 <- rd("D_E1_main_permutation.tsv")
rho_families <- as.character(d0$virus_family)
stopifnot(length(rho_families) == 12L)

# Mitoviridae is in the phylogeny panel but NOT in the beta model: keep a row
# for cross-panel alignment with NO beta and NO CI.
phylo_only <- setdiff(rho_families, beta_families)
family_order <- c(phylo_only, beta_families)

C <- data.table(
  virus_family  = c0$virus_family,
  beta          = as.numeric(c0$beta),
  ci_low        = as.numeric(c0$ci_low_corrected),   # dyadic-robust 95% CI
  ci_high       = as.numeric(c0$ci_high_corrected),
  in_phylogeny  = c0$virus_family %in% rho_families
)
C <- rbind(C, data.table(
  virus_family = phylo_only, beta = NA_real_, ci_low = NA_real_,
  ci_high = NA_real_, in_phylogeny = TRUE
))
C[, family_row := factor(virus_family, levels = rev(family_order))]
fwrite(C, file.path(PLOT, "panel_C_plot_data.tsv"), sep = "\t")

# ---- Panel D: E1 main permutation (12 families) -----------------------------
D <- data.table(
  virus_family = d0$virus_family,
  rho          = as.numeric(d0$observed_rho),
  bh_q         = as.numeric(d0$BH_q_greater),
  permutations = as.integer(d0$permutations)
)
D[, significant := bh_q < 0.05]
D <- D[order(-rho)]
D[, family_row := factor(virus_family, levels = rev(family_order))]
fwrite(D, file.path(PLOT, "panel_D_plot_data.tsv"), sep = "\t")

cat("Built plotting data:\n")
cat("  A rows:", nrow(A), " B nulls:", nrow(B), " C rows:", nrow(C),
    "(beta models:", length(beta_families), ", phylo-only:", paste(phylo_only, collapse = ","), ")",
    " D rows:", nrow(D), " D significant:", sum(D$significant), "/", nrow(D), "\n")
cat("  observed_beta:", format(obs_beta, digits = 12), " empirical_p:", attr(B, "empirical_p"), "\n")
