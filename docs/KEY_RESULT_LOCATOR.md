# Key result locator

The tables below let a reader locate each reported results block and the aggregate
source table behind it. All source tables are derived statistics (TaxID/model level),
not raw third-party records; values are reproduced unchanged from the formal records.

The TaxID-level arthropod/vector metrics table (`04_formal_taxid_arthropod_vector_metrics.tsv`,
5,308 rows) is derived from VIP-DB and sequence-support evidence. Because VIP-DB
redistribution terms are not confirmed, that table is not bundled; values reproduced
from it in the manuscript and supplements are unchanged. Source terms are documented in
`docs/SOURCES_AND_LICENSES.md`.

| Workbook cell / block | What it reports | Source table in `results/` |
|---|---|---|
| Data S1, Table S3, G2 (rows 173-175) | Retention-group Wilcoxon tests: host-family breadth (n=401, W=8628, P=0.0192095851501742), host-order breadth (n=401, W=8487.5, P=0.0107395855221416), maximum distance (n=377, W=7467.5, P=0.00301450921454798) | Supplementary Data S1, Table S3 section G2. Cohort selection and descriptives: `results/12_transmission_mode_sample_flow.tsv` and `results/13_transmission_mode_descriptive.tsv`. |
| Data S1, Table S2, B2 (rows 24-26; values in row 26) | Strict full-dataset A-class global decay model (beta=-1.19531974852378, OR=0.302607180512095, 2,164,240 pairs, 30,700 positive pairs) | Supplementary Data S1, Table S2 section B2. `results/00_FINAL_KEY_NUMBERS.tsv` contains the D2/D3 dataset-size anchors. |
| Data S1, Table S3, O2 (rows 5196-5202) | Four binary-evidence × host-breadth quasi-Poisson(log) estimates | `results/07_binary_evidence_host_range.tsv`; exact estimates in Supplementary Data S1 |
| Data S1, Table S3, E/D/G1/H/S3M2 | Four-mode tests, medians, RdRp65 header wording and P values | `results/09_max_distance_MAIN_STRICT_MULTI.tsv`, `results/11_distance_descriptive_and_resampling.tsv`, `results/22_RdRp65_transmission_sensitivity.tsv`; exact cells in Supplementary Data S1 |
| Data S1, Table S2, A2 and G (null models) | RdRp65 degree-preserving null999: null median beta=-0.134633541316, 2.5%=-0.211370854426, 97.5%=-0.0555080577259, empirical P=0.001 | Supplementary Data S1, Table S2 sections A2 (rows 12-14) and G (rows 190-193). Related results: `results/FINAL_GLOBAL_DYADIC.tsv` (global TaxID dyadic beta) and `results/22_RdRp65_transmission_sensitivity.tsv` (descriptive medians). Iteration-level null table is not bundled. |
| Data S1, Table S3, C1 / main text 4.5 | Grouped binomial interaction model (estimate) | estimate reported in the manuscript and Supplementary Data S1 |
| Data S2 (five sheets) | Overview, Classification, Excluded viruses, Land Flora, References — classification aligned to the frozen tables | see `docs/DATA_DICTIONARY.md` and the classification notes |

D3 equivalence: D3 is the category-A subset of D2 under the same field projection
(69,075 / 71,888 rows), verified key by key; no duplicate D3 copies are provided.
