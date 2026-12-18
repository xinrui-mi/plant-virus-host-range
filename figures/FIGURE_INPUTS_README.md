# Figure input map

This note lists the plot-ready statistical inputs bundled with the figure code and how they correspond to the paths expected by the plotting scripts. The final author-layout figure images are not bundled. No figure was re-rendered while assembling this package.

The plotting scripts were written against the author's working-tree convention and use `PLANTS_R1_ROOT` (an unset placeholder) as an external root. The bundled inputs below are byte-identical copies of the formal plot-ready tables used to produce the manuscript figures. To re-render, point the script's input directory at the bundled location (or copy these files into the directory the script reads).

| Figure | Script | Bundled plot-ready inputs | Script's expected directory |
|---|---|---|---|
| Figure 1 | `fig1/*.R` | `fig1/data_panel/panelA_01_source_venn.tsv`, `panelB_02_top20_virus_families_typed.tsv`, `panelC_01_top20_host_families.tsv`, `panelD_01_country.tsv`, `panelD_03_continent_percent.tsv`, `panelE_01_cumulative_concentration.tsv`, `panelF_01_rarefaction_summary.tsv`, `Figure1d_map_join_QC_v4.tsv` | `PLANTS_R1_ROOT/outputs/Figure1_v4/data_panel/` (and `.../figures/` for the map-join QC file) |
| Figure 2 | `fig2/*.R` | `fig2/data/source/*.tsv`, `fig2/data/plot/*.tsv` | in-repository `fig2/data/` (as coded) |
| Figure 3 / S3 | `fig3/plot_fig3_final.R` | `fig3/data/plot/fig3_panelA.tsv`, `fig3_panelA_venn.tsv`, `fig3_panelB.tsv`, `fig3_panelC_crestored.tsv`, `fig3_panelD.tsv`, `figS3_panelA.tsv`, `figS3_panelB.tsv` | `PLANTS_R1_ROOT/outputs/Figure3_R1_final_20261215/data/plot/` |
| Figure 4 | `fig4/*.R` | `fig4/data/plot/fig4_*.tsv` | in-repository `fig4/data/plot/` (as coded) |
| Figure S1 | `figS1/01_plot_FigS1_R1.R` | `figS1/data/source/rdrp65_01_sharing_by_distance.tsv` | in-repository `figS1/data/source/` (as coded) |
| Figure S2 (12-family phylogeny) | analysis module `02_host_relatedness_and_phylogeny` | family-tree inputs are not bundled (`FAMILY_TREE_DIR` undefined in released config); aggregate results in `results/01_FINAL_main_summary_BH.tsv` | external input required |
| Figure S4 (prioritized-genera stability) | not bundled as a standalone script | Supplementary Data S1, Table S4, sections A and D; author final image not bundled | no standalone script or figure input directory; final image not bundled |

Numeric results quoted in figure captions are also tabulated in Supplementary Data S1 (Tables S2–S4) and in `results/`; see `docs/FIGURE_RENDERING_MAP.tsv` and `docs/KEY_RESULT_LOCATOR.md`.
