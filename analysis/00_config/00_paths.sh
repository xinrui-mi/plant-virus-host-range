#!/usr/bin/env bash
# Source this file from the repository root before running any analysis module:
#   source analysis/00_config/00_paths.sh
#
# It exports the two roots used by every script and nothing else that is
# machine specific. Optional upstream databases that are not redistributed
# with the release can be pointed to with EXTERNAL_DATA_DIR.

_ANALYSIS_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export ANALYSIS_ROOT="${ANALYSIS_ROOT:-${_ANALYSIS_ROOT}}"
export REPO_ROOT="${REPO_ROOT:-$(cd "${ANALYSIS_ROOT}/.." && pwd)}"

export DATA_DIR="${DATA_DIR:-${REPO_ROOT}/data}"
export ANALYSIS_DATA="${ANALYSIS_DATA:-${DATA_DIR}/analysis_data}"

export SEQ_FINAL="${SEQ_FINAL:-${DATA_DIR}/analysis_input/sequence_analysis_input.tsv.gz}"
export ASSOC_FINAL="${ASSOC_FINAL:-${DATA_DIR}/analysis_input/association_analysis_input.tsv.gz}"
export ARTH_SEQ_FINAL="${ARTH_SEQ_FINAL:-${ANALYSIS_DATA}/arthropod_sequence_evidence_FINAL.tsv.gz}"
export ARTH_UNION="${ARTH_UNION:-${ANALYSIS_DATA}/arthropod_sequence_supported_union.tsv.gz}"
export VIPDB_NORMALIZED="${VIPDB_NORMALIZED:-${ANALYSIS_DATA}/VIPDB_relation_normalized.tsv.gz}"
export VIPDB_VIRUS_LEVEL="${VIPDB_VIRUS_LEVEL:-${ANALYSIS_DATA}/VIPDB_virus_level_summary.tsv.gz}"
export PRIORITIZED_EVIDENCE="${PRIORITIZED_EVIDENCE:-${DATA_DIR}/external_evidence/prioritized_genera_external_evidence.tsv}"
export CANDIDATE_EVIDENCE="${CANDIDATE_EVIDENCE:-${DATA_DIR}/external_evidence/candidate_external_evidence.tsv.gz}"
export PHYLO_DIR="${PHYLO_DIR:-${ANALYSIS_DATA}/phylogeny}"
# The standalone TSWV isolate/trees module is not part of this release.

# Optional, non-redistributed upstream inputs (tree rebuilding only).
export EXTERNAL_DATA_DIR="${EXTERNAL_DATA_DIR:-}"
export ALL_THREE_FASTA="${ALL_THREE_FASTA:-${EXTERNAL_DATA_DIR}/all_three_source.fasta}"
export RDRP_CORE_FASTA="${RDRP_CORE_FASTA:-${EXTERNAL_DATA_DIR}/08_RdRP_core.faa}"
export VIPDB_RAW="${VIPDB_RAW:-${EXTERNAL_DATA_DIR}/VIPDB_relation_raw.xlsx}"
export DNA_GENBANK="${DNA_GENBANK:-${EXTERNAL_DATA_DIR}/dna_allaccession.gb}"
export PFAM_HMM="${PFAM_HMM:-${EXTERNAL_DATA_DIR}/Pfam-A.hmm}"

export NCORES="${NCORES:-12}"
