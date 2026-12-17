# External inputs and redistribution notes

Third-party data referenced by the analysis (not bundled as payload; obtain from the
original providers and observe their licences):

- NCBI Virus / GenBank sequences and taxonomy (full taxdump not bundled).
- ICTV Virus Metadata Resource, MSL41.v1 (Zenodo records 19154110 and 21694279).
- Virus–Host DB relation tables and, separately, the Virus–Insect–Plant Database
  (VIP-DB) for documented insect vector and transmission-mode records. These are
  distinct resources and are not used interchangeably.
- Land Flora RNA virome release (sequence and SRA geography data).

Raw download scripts and query strings are not bundled; see `docs/SOURCES_AND_LICENSES.md`
for source versions and licence status. Harmonised inputs bundled here carry citations
to their source; no licence decision over third-party data is made by this repository.

## Per-module dependency status

This repository is NOT fully self-contained. The release preflight (`analysis/00_config/00_preflight.R`)
verifies only shipped files. For each analysis module:

| Module | Code bundled | Data / results bundled | External input required (not bundled) | Execution-level check |
|---|---|---|---|---|
| 01 dataset summary / clustering | yes | result tables in `results/` | raw source FASTA, Pfam HMM (rebuild only) | not re-executed |
| 02 host-relatedness 03A/03B, dyadic | yes | result tables in `results/` | original HPC analysis tree via `PLANTS_R1_ROOT` / `HPC_ROOT` | static check only |
| 02 phylogeny 03F/03G | yes | global dyadic result tables | family-tree files under `FAMILY_TREE_DIR` (undefined in released config) | static check only; not standalone-runnable |
| 03 transmission ecology 04A | yes | Firth result tables in `results/` | VIPDB raw workbook (third party) or derived files under `data/analysis_data/` | static check only; not standalone-runnable |
| 04 genus-host network | yes | plot-ready inputs + result tables | original HPC intermediate tables via neutralized roots | static check only |
| 05 vector contextualization 06A/06B | yes | result tables in `results/` | prioritized external-evidence table under `data/external_evidence/` | static check only |
| Figures 1-4, S1-S4 | yes | formal plot-ready inputs under `figures/fig*/data/` for Figs 1, 2, 3, 4 and S1; see `figures/FIGURE_INPUTS_README.md` | final author-layout images (not bundled); Fig S2/S3/S4 are drawn from analysis modules | figure rendering not re-executed |

The standalone TSWV isolate/trees case study of the original submission is not part
of this release; its configuration and enforced preflight dependencies were removed.
TSWV records within the final overall dataset remain in the curated tables.
