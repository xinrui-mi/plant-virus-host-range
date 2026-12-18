# Curated metadata

- `curated/plant_virus_sequence_dataset.tsv.gz` contains 74,603 records and 18 columns, keyed by `sequence_id`.
- `curated/virus_host_association_dataset.tsv.gz` contains 77,467 records and 33 columns, keyed by `sequence_id` and `host_taxid`.

| Source | Sequences | Associations |
|---|---:|---:|
| NCBI Virus only | 69,017 | 69,017 |
| NCBI Virus + Virus–Host DB | 2,227 | 3,758 |
| Virus–Host DB only | 843 | 2,176 |
| Land Flora RNA virome | 2,516 | 2,516 |
| Total | 74,603 | 77,467 |

The primary dataset includes categories A (69,075 sequences and 71,888 associations) and C (5,528 sequences and 5,579 associations). See [Supplementary Data S2](../supplementary/Supplementary_Data_S2.xlsx) for classification decisions. The curated tables do not include a category column.

## Reconstructing categories A and C

The curated tables carry no category column; categories can be recovered from the public files alone.

- **Records with a virus TaxID.** Use the `Classification` sheet of Supplementary Data S2. A record belongs to category A (the strict sensitivity-analysis dataset, D3) when its virus TaxID is a final, retained A decision with `in_final_D3 = yes`; it belongs to category C when the TaxID is a final C decision (`in_final_D2 = yes`, `in_final_D3 = no`). Join on `virus_taxid`.
- **TaxID-free Land Flora records.** These have no virus TaxID and are not present in the TaxID-level `Classification` sheet. Use the source flag `landflora_strict_plant_infection`: records flagged `TRUE` belong to category A, and records flagged `FALSE` belong to category C, **except** for 27 records listed at the end of the `Land Flora` sheet of Supplementary Data S2. Those 27 carry the original strict flag but were assigned to final category C because MP-positive plant infection was not verified per genome. Exclude them from category A.

The flag `landflora_strict_plant_infection` is the original source label, not the final category of this study; the 27 exceptions are the difference between the source label A count (841) and the final Land Flora A count (814). Applying these rules to the two curated tables recovers D3 (69,075 sequences / 71,888 associations / 4,119 nonempty virus TaxIDs) and category C (5,528 / 5,579 / 1,189), with Land Flora A = 814 and C = 1,702; the key-by-key result is identical to the frozen final tables.

See [column definitions](../docs/DATA_DICTIONARY.md) and [source terms](../docs/SOURCES_AND_LICENSES.md).
