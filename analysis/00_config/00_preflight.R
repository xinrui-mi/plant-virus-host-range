# ---------------------------------------------------------------------------
# Release preflight for the public repository.
#
# Scope (deliberately narrow): verify the integrity of the files and tables that
# are actually SHIPPED in this release, and report -- without failing -- the
# status of inputs that are documented as external / not bundled.
#
# This is a FILE-LEVEL check only. It does NOT execute any scientific analysis,
# fit any model, rebuild any tree or submit any job. Passing this check means
# "the released files are present and structurally as documented", NOT that any
# analysis module was reproduced end-to-end.
#
# Run from the repository root:
#   source analysis/00_config/00_paths.sh
#   bash analysis/00_config/00_preflight.sh
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({library(data.table)})
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "00_config", "00_config.R"))
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "00_config", "00_helpers.R"))

fails <- character(0)
note  <- function(...) cat(..., "\n")
fail  <- function(msg) { fails <<- c(fails, msg); cat("  FAIL:", msg, "\n") }

# ---------------------------------------------------------------------------
# 1. Files shipped with the release (missing / corrupt => FAIL).
# ---------------------------------------------------------------------------
note("== 1. Released files (required) ==")
CUR_SEQ   <- file.path(PIPE_ROOT, "curated", "plant_virus_sequence_dataset.tsv.gz")
CUR_ASSOC <- file.path(PIPE_ROOT, "curated", "virus_host_association_dataset.tsv.gz")
S1 <- file.path(REPO_ROOT, "supplementary", "Supplementary_Data_S1.xlsx")
S2 <- file.path(REPO_ROOT, "supplementary", "Supplementary_Data_S2.xlsx")

released <- c(
  "curated sequence table"       = CUR_SEQ,
  "curated association table"    = CUR_ASSOC,
  "analysis-input sequence"      = SEQ_FINAL,
  "analysis-input association"   = ASSOC_FINAL,
  "Supplementary Data S1"        = S1,
  "Supplementary Data S2"        = S2
)
for (nm in names(released)) {
  if (!file.exists(released[[nm]])) {
    fail(paste0(nm, " missing: ", released[[nm]]))
  } else {
    note("  OK  ", nm)
  }
}

# SHA256 of the four locked deliverables (authoritative values, release 19a).
LOCKED_SHA <- c(
  CUR_SEQ   = "99e30a4c84f7402f1be42237b17b1e196d43f0222648309242f31a46f7ba14a2",
  CUR_ASSOC = "9c9ef0f1baea01834bf8906a37dc68e715848ce36d6ab30afee1eb561f571fef",
  S1        = "488e05e50a7d8cc2f23515f28a17425067e94fc3f400541a392492fff3cb1f00",
  S2        = "458d2ff376449141322ba616a23cf26f3318f0bf8164b8ed046a16a20d16e441"
)
note("== 2. Locked-file SHA256 ==")
for (nm in names(LOCKED_SHA)) {
  p <- switch(nm, CUR_SEQ=CUR_SEQ, CUR_ASSOC=CUR_ASSOC, S1=S1, S2=S2)
  if (!file.exists(p)) next
  # Use system shasum for portability (no extra R dependency).
  got <- system2("shasum", c("-a", "256", shQuote(p)), stdout = TRUE)
  got <- sub("^([0-9a-fA-F]+).*", "\\1", got[1])
  if (tolower(got) != tolower(LOCKED_SHA[[nm]])) {
    fail(paste0("SHA256 mismatch for ", nm, ": got ", got, " expected ", LOCKED_SHA[[nm]]))
  } else {
    note("  OK  ", nm, " SHA256")
  }
}

# ---------------------------------------------------------------------------
# 3. Table structure: exact header equality against the shipped layouts.
#    Curated tables and analysis-input tables have DIFFERENT field sets and are
#    checked separately. 'arthropod_sequence_supported' belongs to the curated
#    tables only and is NOT required in the analysis-input tables.
# ---------------------------------------------------------------------------
note("== 3. Table headers ==")
CUR_SEQ_COLS <- c("sequence_id","sequence_length_nt","source","virus_taxid","virus_realm",
  "virus_kingdom","virus_phylum","virus_class","virus_order","virus_family","virus_genus",
  "virus_species","genome_type","vc80_final_id","rdrp65_unit_id","association_row_n",
  "arthropod_sequence_supported","arthropod_evidence_codes")
CUR_ASSOC_COLS <- c("sequence_id","source_record_id","source","sequence_length_nt","virus_taxid",
  "virus_realm","virus_kingdom","virus_phylum","virus_class","virus_order","virus_family",
  "virus_genus","virus_species","genome_type","host_taxid","host_taxonomy_current_rank",
  "host_phylum","host_class","host_order","host_family","host_genus","host_species",
  "country","continent","vc80_final_id","rdrp65_unit_id","arthropod_sequence_supported",
  "arthropod_evidence_codes","landflora_record_id","landflora_new_virus_id",
  "landflora_evidence_tier","landflora_strict_plant_infection","landflora_host_resolution_rank")
AI_SEQ_COLS <- c("sequence_id","virus_realm","virus_kingdom","virus_phylum","virus_class",
  "virus_order","virus_family","virus_genus","virus_species","virus_taxid","virus_ictv_match_rank",
  "virus_type","genome","vc80_final_id","rdrp_operational_cluster_id","source_label_4way",
  "source_LandFlora")
AI_ASSOC_COLS <- c("sequence_id","virus_realm","virus_kingdom","virus_phylum","virus_class",
  "virus_order","virus_family","virus_genus","virus_species","virus_taxid","virus_ictv_match_rank",
  "virus_type","genome","host_kingdom","host_phylum","host_class","host_order","host_family",
  "host_genus","host_species","host_taxid","country","continent","vc80_final_id",
  "rdrp_operational_cluster_id","landflora_record_id","landflora_strict_plant_infection",
  "source_label_4way","source_LandFlora")

chk_header <- function(path, expected, label) {
  if (!file.exists(path)) return(invisible(NULL))
  hdr <- names(fread_any(path, sep = "\t", nrows = 0, showProgress = FALSE))
  if (!identical(hdr, expected)) {
    fail(paste0(label, " header differs from released layout (got ", length(hdr),
                " cols, expected ", length(expected), ")"))
  } else note("  OK  ", label, " header (", length(hdr), " cols)")
}
chk_header(CUR_SEQ,   CUR_SEQ_COLS,   "curated sequence (18 cols)")
chk_header(CUR_ASSOC, CUR_ASSOC_COLS, "curated association (33 cols)")
chk_header(SEQ_FINAL, AI_SEQ_COLS,    "analysis-input sequence (17 cols)")
chk_header(ASSOC_FINAL, AI_ASSOC_COLS,"analysis-input association (29 cols)")

# ---------------------------------------------------------------------------
# 4. Row totals: hard-assert the current official release sizes.
# ---------------------------------------------------------------------------
note("== 4. Row totals ==")
seq_n   <- nrow(fread_any(SEQ_FINAL,   sep="\t", select="sequence_id", showProgress=FALSE))
assoc_n <- nrow(fread_any(ASSOC_FINAL, sep="\t", select="sequence_id", showProgress=FALSE))
if (seq_n != 74603L) {
  fail(paste0("analysis-input sequence rows = ", seq_n, "; expected 74603"))
} else {
  note("  OK  sequence rows = 74603")
}
if (assoc_n != 77467L) {
  fail(paste0("analysis-input association rows = ", assoc_n, "; expected 77467"))
} else {
  note("  OK  association rows = 77467")
}

# Curated source values (four official labels only).
note("== 5. Curated source values ==")
SRC_SEQ <- c("NCBI Virus only","NCBI Virus + Virus–Host DB","Virus–Host DB only","Land Flora RNA virome")
cs <- fread_any(CUR_SEQ, sep="\t", select="source", showProgress=FALSE)[[1]]
bad <- setdiff(unique(cs), SRC_SEQ)
if (length(bad)) {
  fail(paste0("unexpected source label(s) in curated sequence table: ", paste(bad, collapse=", ")))
} else {
  note("  OK  curated source labels (4 official values)")
}

# ---------------------------------------------------------------------------
# 6. External / not-bundled inputs: REPORT ONLY, never FAIL.
#    These are documented in docs/EXTERNAL_INPUTS.md and docs/REPRODUCIBILITY.md.
# ---------------------------------------------------------------------------
note("== 6. External / not-bundled inputs (reported, not required) ==")
ext <- c(
  "derived arthropod evidence (04A)" = ARTH_SEQ_FINAL,
  "VIPDB normalized (04A)"           = VIPDB_NORMALIZED,
  "VIPDB virus-level (04A)"          = VIPDB_VIRUS_LEVEL,
  "prioritized external evidence"    = PRIORITIZED_EVIDENCE,
  "family trees (03F/03G)"           = file.path(ANALYSIS_DATA, "phylogeny")
)
for (nm in names(ext)) {
  note("  ", if (file.exists(ext[[nm]])) "AVAILABLE  " else "NOT BUNDLED", "  ", nm, ": ", ext[[nm]])
}
note("  Historical TSWV standalone module is NOT part of this release; its tree/metadata inputs are not checked.")

# ---------------------------------------------------------------------------
# Result.
# ---------------------------------------------------------------------------
if (length(fails)) {
  cat("\nPREFLIGHT FAIL (", length(fails), " issue(s)):\n", sep="")
  cat("  - ", fails, "\n", sep="")
  quit(status = 1, save = "no")
}
cat("\nRelease preflight PASS (shipped files present, structurally valid, hashes match).\n")
cat("NOTE: this is a FILE-LEVEL check; no scientific analysis was executed.\n")
