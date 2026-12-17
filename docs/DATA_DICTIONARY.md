# Data dictionary

| Source | Sequences | Associations |
|---|---:|---:|
| NCBI Virus only | 69,017 | 69,017 |
| NCBI Virus + Virus–Host DB | 2,227 | 3,758 |
| Virus–Host DB only | 843 | 2,176 |
| Land Flora RNA virome | 2,516 | 2,516 |
| Total | 74,603 | 77,467 |

## plant_virus_sequence_dataset.tsv.gz

One row per unique `sequence_id` (74,603 rows, 18 columns). Key = `sequence_id`.

| # | Column | Description |
|---:|---|---|
| 1 | sequence_id | Unique sequence identifier (accession or source-specific identifier). |
| 2 | sequence_length_nt | Sequence length in nucleotides. |
| 3 | source | Integrated source label, one of four original public values: `NCBI Virus only`, `NCBI Virus + Virus–Host DB`, `Virus–Host DB only`, `Land Flora RNA virome`. Counts 69,017 / 2,227 / 843 / 2,516. |
| 4 | virus_taxid | Virus taxonomic identifier. |
| 5 | virus_realm | ICTV realm. |
| 6 | virus_kingdom | ICTV kingdom. |
| 7 | virus_phylum | ICTV phylum. |
| 8 | virus_class | ICTV class. |
| 9 | virus_order | ICTV order. |
| 10 | virus_family | ICTV family. |
| 11 | virus_genus | ICTV genus. |
| 12 | virus_species | Virus species or source taxon name. |
| 13 | genome_type | Genome type, `DNA` or `RNA`. |
| 14 | vc80_final_id | Final VC80 cluster identifier. |
| 15 | rdrp65_unit_id | RdRp65 operational cluster unit. |
| 16 | association_row_n | Number of association records for the sequence. |
| 17 | arthropod_sequence_supported | `TRUE` if the sequence has integrated S0/S1/S2 arthropod-associated sequence evidence (4,307 sequences), otherwise `FALSE`. Verified per key against the formal sequence-level evidence file. |
| 18 | arthropod_evidence_codes | Evidence codes (`S0`, `S1`, `S2`, semicolon-joined) for supported sequences; empty otherwise. Verified per key. The three codes may overlap on the same sequence (S0=7, S1=1,862, S2=4,259 sequences; union=4,307), so their counts must not be added; see `results/02_evidence_counts.tsv`. |

## virus_host_association_dataset.tsv.gz

One row per (sequence_id, host_taxid) association (77,467 rows, 33 columns). Key
= `sequence_id` × `host_taxid`, unique across all rows.

| # | Column | Description |
|---:|---|---|
| 1 | sequence_id | Sequence identifier (foreign key to sequence table). |
| 2 | source_record_id | Source record identifier. |
| 3 | source | Source label, four original public values. Counts 69,017 / 3,758 / 2,176 / 2,516. |
| 4 | sequence_length_nt | Sequence length in nucleotides. |
| 5 | virus_taxid | Virus taxonomic identifier. |
| 6 | virus_realm | ICTV realm. |
| 7 | virus_kingdom | ICTV kingdom. |
| 8 | virus_phylum | ICTV phylum. |
| 9 | virus_class | ICTV class. |
| 10 | virus_order | ICTV order. |
| 11 | virus_family | ICTV family. |
| 12 | virus_genus | ICTV genus. |
| 13 | virus_species | Virus species or source taxon name. |
| 14 | genome_type | Genome type, `DNA` or `RNA`. |
| 15 | host_taxid | Host taxonomic identifier. |
| 16 | host_taxonomy_current_rank | Current taxonomic rank of the host. |
| 17 | host_phylum | Host phylum. |
| 18 | host_class | Host class. |
| 19 | host_order | Host order. |
| 20 | host_family | Host family. |
| 21 | host_genus | Host genus. |
| 22 | host_species | Host species. |
| 23 | country | Country of record. |
| 24 | continent | Continent of record. |
| 25 | vc80_final_id | Final VC80 cluster identifier. |
| 26 | rdrp65_unit_id | RdRp65 operational cluster unit. |
| 27 | arthropod_sequence_supported | `TRUE` if the sequence has arthropod-associated sequence evidence (4,428 association records across 4,307 sequences), otherwise `FALSE`. Propagated per key from the verified sequence-level evidence. |
| 28 | arthropod_evidence_codes | Evidence codes for supported sequences; empty otherwise. |
| 29 | landflora_record_id | Land Flora source record identifier. |
| 30 | landflora_new_virus_id | Land Flora assigned virus identifier. |
| 31 | landflora_evidence_tier | Land Flora evidence tier. |
| 32 | landflora_strict_plant_infection | Source-level strict plant-infection flag for Land Flora records (TRUE=841, FALSE=1,675). This is the original source label, not the final category of this study: 27 TRUE records were assigned to final category C because MP-positive plant infection was not verified per genome. The 27 records are listed in the Land Flora sheet of Supplementary Data S2. |
| 33 | landflora_host_resolution_rank | Host resolution rank for Land Flora records. |

## Notes

The 2,516 Land Flora records have no virus TaxID. Evidence codes refer to sequence evidence and do not establish vector transmission. The same sequence may have multiple host associations. The source counts above refer to each table separately.
