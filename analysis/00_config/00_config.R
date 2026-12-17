# ---------------------------------------------------------------------------
# Shared configuration for the released manuscript analysis code.
#
# The released repository ships the curated and analysis-input tables, the
# analysis/figure code and derived result tables. It is NOT fully self-contained:
# several modules additionally require inputs that are not bundled here -- derived
# files under <repo>/data/analysis_data and <repo>/data/external_evidence, family
# trees (FAMILY_TREE_DIR, used by 03F/03G), and non-redistributable upstream raw
# sources (NCBI Virus dumps, Virus-Host DB dumps, VIPDB raw workbook, Pfam HMM,
# source GenBank records) reachable only through EXTERNAL_DATA_DIR. See
# docs/REPRODUCIBILITY.md and docs/EXTERNAL_INPUTS.md for the exact status of
# each dependency. Passing the release preflight verifies shipped files only;
# it does not imply end-to-end reproduction of any analysis.
#
# Run `source analysis/00_config/00_paths.sh` from the repository root before
# running any module.
# ---------------------------------------------------------------------------

ANALYSIS_ROOT <- Sys.getenv("ANALYSIS_ROOT", unset = "")
if (!nzchar(ANALYSIS_ROOT)) {
  stop("ANALYSIS_ROOT is not set. From the repository root run:\n  source analysis/00_config/00_paths.sh")
}
ANALYSIS_ROOT <- normalizePath(ANALYSIS_ROOT, winslash = "/", mustWork = TRUE)
REPO_ROOT <- dirname(ANALYSIS_ROOT)
PROJECT_ROOT <- REPO_ROOT          # kept for compatibility with module scripts
PIPE_ROOT <- file.path(REPO_ROOT, "data")

DATA_DIR <- file.path(REPO_ROOT, "data")
ANALYSIS_DATA <- file.path(DATA_DIR, "analysis_data")

# --- Released analysis-ready inputs (deterministic projections of the final master tables)
SEQ_FINAL <- file.path(DATA_DIR, "analysis_input", "sequence_analysis_input.tsv.gz")
ASSOC_FINAL <- file.path(DATA_DIR, "analysis_input", "association_analysis_input.tsv.gz")

# --- Released derived analysis inputs
ARTH_SEQ_FINAL <- file.path(ANALYSIS_DATA, "arthropod_sequence_evidence_FINAL.tsv.gz")
VIPDB_NORMALIZED <- file.path(ANALYSIS_DATA, "VIPDB_relation_normalized.tsv.gz")
VIPDB_VIRUS_LEVEL <- file.path(ANALYSIS_DATA, "VIPDB_virus_level_summary.tsv.gz")
PRIORITIZED_EVIDENCE <- file.path(DATA_DIR, "external_evidence", "prioritized_genera_external_evidence.tsv")
# candidate_external_evidence.tsv.gz is NOT redistributed in the public release;
# 06A treats it as optional and falls back to the published prioritized-genera table above.
CANDIDATE_EVIDENCE <- file.path(DATA_DIR, "external_evidence", "candidate_external_evidence.tsv.gz")
# NOTE: the standalone TSWV isolate/trees module of the original submission is not
# part of this release; its TSWV tree/metadata path variables were removed. TSWV
# records in the final overall dataset are retained normally in the curated tables.

# --- Non-redistributable upstream inputs (optional; only needed to rebuild trees)
EXTERNAL_DATA_DIR <- Sys.getenv("EXTERNAL_DATA_DIR", unset = "")
ALL_THREE_FASTA <- file.path(EXTERNAL_DATA_DIR, "all_three_source.fasta")
RDRP_CORE_FASTA <- file.path(EXTERNAL_DATA_DIR, "08_RdRP_core.faa")
VIPDB_RAW <- file.path(EXTERNAL_DATA_DIR, "VIPDB_relation_raw.xlsx")
DNA_GENBANK <- file.path(EXTERNAL_DATA_DIR, "dna_allaccession.gb")
PFAM_HMM <- file.path(EXTERNAL_DATA_DIR, "Pfam-A.hmm")

# ---------------------------------------------------------------------------
# Analysis parameters (frozen; identical to the submitted analysis).
# ---------------------------------------------------------------------------
SEED <- 20260813L
FIG2_RAREFACTION_ITER <- 100L
FIG3_NULL_ITER <- as.integer(Sys.getenv("FIG3_NULL_ITER", "999"))
FIG3_RDRP_NULL_ITER <- as.integer(Sys.getenv("FIG3_RDRP_NULL_ITER", "999"))
FIG3_SWAP_MULTIPLIER <- 5L
FIG3_MAX_SWAPS <- 300000L
FIG3_SENSITIVITY_ITER <- 50L
FIG3_SUBSAMPLE_FRACTION <- 0.70
FIG3_TREE_PERM_ITER <- 999L
FIG5_ROBUSTNESS_ITER <- as.integer(Sys.getenv("FIG5_ROBUSTNESS_ITER", "200"))
FIG5_ROBUSTNESS_FRACTION <- 0.80
FIG5_HOST_Q <- 0.95
FIG5_BRIDGE_Q <- 0.75
FIG5_SUPPORT_MIN <- 10L
FIG5_PROJECTION_NULL_ITER <- as.integer(Sys.getenv("FIG5_PROJECTION_NULL_ITER", "999"))
NCORES <- as.integer(Sys.getenv("NCORES", "12"))
