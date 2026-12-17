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

See [column definitions](../docs/DATA_DICTIONARY.md) and [source terms](../docs/SOURCES_AND_LICENSES.md).
