# Analysis modules

The code is organised into numbered modules; script file names keep their analysis
labels, which do not always match figure numbers.

| Module | Content |
|---|---|
| 00_config | shared configuration helpers and source-tracing scripts (`upstream/`) |
| 01_dataset_summary | clustering / dataset framework code |
| 02_host_relatedness_and_phylogeny | host distance, null models, dyadic inference, phylogeny |
| 03_arthropod_transmission_ecology | vector evidence normalisation, Firth models |
| 04_genus_host_network | bipartite network, robustness, prioritised genera |
| 05_vector_contextualization | external evidence and support-adjusted sensitivity |

Scripts reference their analysis root via path constants; see each module for exact
inputs and `docs/EXTERNAL_INPUTS.md` for externally sourced files. The TSWV case study
from the earlier submission is not restored; Orthotospovirus is retained in the
classification and evidence tables. Figures 5 / S5 and Table S5 are not part of this release.
