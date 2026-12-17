# Analysis inputs

`sequence_analysis_input.tsv.gz` — 74,603 rows, 17 columns.
`association_analysis_input.tsv.gz` — 77,467 rows, 29 columns.

Only the compressed (`.gz`) copies are distributed; their decompressed bytes are
identical to the uncompressed tables. Set `ANALYSIS_ROOT` before running code that
reads these files (see `analysis/00_config/00_paths.sh`).

Generated from the complete curated tables by pure field projection (column selection
and source-label mapping); no scientific values were recomputed. `source_label_4way`
carries the four-way source label and `source_LandFlora` marks Land Flora records;
in the association table both are mapped from the record-level source fields using
the (sequence_id, host_taxid) key. Internal QC fields with no analysis code dependency
are omitted from the projection.
