# Host Relatedness and Variation in Host Use across Plant Virus Lineages Worldwide

Analysis and data companion for a global study of plant-virus host use. The formal analysis resource comprises 74,603 virus sequences and 77,467 virus–host association records spanning 64 virus families, 295 plant families and 184 countries/regions.

## Repository structure

```
data/
  curated/          complete information tables (74,603 sequences / 77,467 associations), .tsv.gz
  analysis_input/   field-projected analysis inputs (17-column sequence / 29-column association)
analysis/           00_config .. 05_vector_contextualization
figures/             plotting code and code-required data panels
results/             derived result tables underlying the manuscript
supplementary/       Supplementary Data S1 and S2 workbooks and their notes
docs/                field dictionary, result locator, sources/licensing, reproducibility
environment/         R / Python versions and package pins
checksums/           SHA256SUMS.txt
```

## Curated datasets

The two compressed tables in `data/curated/` contain 74,603 sequences (18 columns) and 77,467 associations (33 columns). See [the data dictionary](docs/DATA_DICTIONARY.md) for all column definitions and [the data guide](data/README.md) for counting units and biological categories.

The primary study set is categories A + C; classification decisions and biological categories are documented in Supplementary Data S2. The curated tables themselves carry no category column. The separate analysis inputs contain 17 and 29 fields. Some scripts rely on external inputs and project configuration; see [reproducibility notes](docs/REPRODUCIBILITY.md) before running them.

## Analysis and figure code

Analysis modules are under `analysis/` (00–05). Figure code and its data panels are
under `figures/`. Entry points and input requirements are listed in `analysis/README.md`
and `docs/FIGURE_RENDERING_MAP.tsv`.

## Software environment

Versions and package pins are in `environment/`. Scripts use neutralized path-root
placeholders; set them to local paths before running. Static file/path and content
checks were performed; the scientific analyses were not re-run while assembling this
package. See `docs/REPRODUCIBILITY.md`.

## Data sources and licensing

Tables integrate NCBI Virus/GenBank, Virus–Host DB and Land Flora RNA virome records.
Some sources impose non-commercial share-alike or unconfirmed redistribution terms.
See `docs/SOURCES_AND_LICENSES.md` and `LICENSE_DATA` for what can be redistributed and how to obtain source records.
This is not presented as an unrestricted open data release.
