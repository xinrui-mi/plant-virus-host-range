# Data sources and licensing

This repository accompanies the study "Host Relatedness and Variation in Host Use
across Plant Virus Lineages Worldwide". The two curated tables contain 74,603
sequence records (18 columns) and 77,467 virus–host associations (33 columns).

The tables integrate records from several sources and are **not** released under a
single blanket licence. Source fields and record-level source labels are preserved.
The terms below reflect each source's own conditions; this note does not re-license
third-party content. The authors' compilation and original contributions to the
curated tables are offered under the CC BY-NC-SA 4.0 licence stated in
`LICENSE_DATA`; third-party records keep their own terms. Status classes: **CONFIRMED** (terms verified from an official page or API),
**CONDITIONAL** (terms verified but impose conditions, or their coverage of the
exact distributed table is unconfirmed), **UNVERIFIED** (no authoritative
redistribution terms located).

## Source versions and licence evidence

| Source | Version used | Terms verified | Status |
|---|---|---|---|
| NCBI GenBank / NCBI Virus / Taxonomy | Frozen D2 master; NCBI Taxonomy fields | NCBI "places no restrictions on the use or distribution" of its data (NCBI policy); acknowledge NLM | CONFIRMED (general policy) |
| ICTV MSL41.v1 / VMR v5 | MSL41.v1 (Zenodo 19154110), VMR v5 (Zenodo 21694279) | CC BY 4.0 | CONFIRMED |
| Virus–Host DB | Shared and VHDB-only records | CC BY-NC-SA 4.0 (official notice); cite Mihara et al. 2016 | CONDITIONAL |
| VIP-DB | Vector evidence used in analyses; no raw table redistributed | Article CC BY 4.0; no database redistribution terms located | UNVERIFIED |
| Land Flora RNA virome | 2,516 frozen association rows; Figshare 10.6084/m9.figshare.30688322.v7 | DataCite rights `cc-by-4.0` | CONFIRMED (dataset level) |

## Analysis and figure code

Author-written analysis and figure code under `analysis/` and `figures/` is covered
by the MIT licence in `LICENSE`. See `LICENSE_DATA` for the scope statement applying
to data and supplementary materials.

## NCBI (GenBank / NCBI Virus / NCBI Taxonomy)

NCBI states that it "places no restrictions on the use or distribution" of the data
it distributes and asks users to acknowledge the National Library of Medicine
(https://www.ncbi.nlm.nih.gov/home/about/policies.shtml). Records in GenBank may
remain subject to rights retained by individual submitters or by the jurisdiction of
origin. The tables carry taxonomy fields and stable identifiers, not sequence
payloads. NCBI is acknowledged as the source of virus and host taxonomy fields.
Status: **CONFIRMED** under the general NCBI policy; no waiver of submitter-specific
rights is claimed.

## Virus–Host DB (VHDB)

- Source: Mihara et al. (2016), *Viruses* 8:66, doi:10.3390/v8030066.
- Official database: https://www.genome.jp/virushostdb/
- Licence: Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International
  (CC BY-NC-SA 4.0), https://creativecommons.org/licenses/by-nc-sa/4.0/
  (database notice: https://www.genome.jp/virushostdb/about).

This study integrated, standardised and filtered VHDB records. Source labels are
preserved at the record level: 2,227 sequence records and 3,758 association records
are marked `NCBI Virus + Virus–Host DB`, and 843 sequences / 2,176 associations are
marked `Virus–Host DB only`. The official notice specifies CC BY-NC-SA 4.0 but does
not explicitly address bulk-download tables, and no separate machine-readable licence
file was located. Conditions applying to reuse of these records are attribution
(credit the database and cite Mihara et al. 2016), NonCommercial (use limited to
non-commercial purposes) and ShareAlike (adapted material distributed under a
licence with the same elements). These are reuse conditions, not a statement that
redistribution is categorically prohibited. Status: **CONDITIONAL**; the applicable
package licence for the integrated tables is stated in `LICENSE_DATA`.

## Land Flora RNA virome

- Dataset DOI / version: 10.6084/m9.figshare.30688322.v7.
- Licence: DataCite `cc-by-4.0`, Creative Commons Attribution 4.0 International
  (https://creativecommons.org/licenses/by/4.0/).

The 2,516 Land Flora records are traceable to the v7 dataset by
`landflora_record_id`. The dataset-level rights are CC BY 4.0; the "all rights
reserved" statement on the associated article applies to the article, not the
dataset. No file-level clause conflicting with the dataset-level licence was
identified in the archived deposit metadata. Status: **CONFIRMED** at dataset level.

## VIP-DB (third-party vector detail)

VIP-DB was used for documented insect-vector and transmission-mode evidence in the
analyses. Detailed raw VIP-DB vector records are **not** redistributed in the public
tables; only author-derived summary results appear in `results/`. The associated
article is open access, which is not evidence of a licence over the database
content. Status: **UNVERIFIED** for database-content redistribution; raw detail
excluded.

The `arthropod_sequence_supported` and `arthropod_evidence_codes` columns are
author-compiled evidence flags derived from publicly available sequence records and
the study's own sequence-support curation. They are distinct from VIP-DB's raw
vector-detail records and do not contain VIP-DB table content.

## Counts by source

| Source | Sequences | Associations |
|---|---:|---:|
| NCBI Virus only | 69,017 | 69,017 |
| NCBI Virus + Virus–Host DB | 2,227 | 3,758 |
| Virus–Host DB only | 843 | 2,176 |
| Land Flora RNA virome | 2,516 | 2,516 |
| Total | 74,603 | 77,467 |
