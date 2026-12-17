# Reproducibility statement

This package separates four layers of material.

- **Complete data layer.** `data/curated/` holds the complete sequence and association
  tables (74,603 / 77,467 rows), and `data/analysis_input/` holds the field-projected
  analysis inputs. D3 (69,075 / 71,888) is the category-A subset of D2.
- **Derived layer.** `results/` holds derived result tables; `analysis/` and `figures/`
  hold analysis and figure code. These were statically checked (presence, SHA256,
  anchor-value cross-checks), not re-executed as scientific analyses.
- **Figure-rendering layer.** Figures were rendered from formal plot-ready inputs or
  are author-provided final images, as recorded in `FIGURE_RENDERING_MAP.tsv`.
  The bundled plot-ready inputs for Figures 1, 2, 3, 4 and S1 and their path mapping
  are documented in `figures/FIGURE_INPUTS_README.md`.
- **Upstream raw layer.** Raw download scripts, query strings and interactive
  raw-to-tidy curation steps are not bundled. See `EXTERNAL_INPUTS.md`.

Status labels in the output maps: `STATIC_CHECK_ONLY` (files present and content
checked, not executed), `VERIFIED_BY_EXECUTION` (figure rendering re-run from bundled
inputs with acceptance passing), `FINAL_AUTHOR_IMAGE` (figure image provided by the
authors), and `NOT_APPLICABLE` (not part of this release).

Path roots in scripts are neutralized placeholders (`PLANTS_R1_ROOT`, `HPC_ROOT`,
`EXTERNAL_ROOT`); set them to local paths before re-entry. No clustering, model
fitting or other scientific analysis was run while assembling this package.

## Required configuration

The 03F, 03G and 04A scripts source `analysis/00_config/00_config.R` and `00_helpers.R`; both are bundled (restored from the released code commit, byte-identical, no machine-specific paths or credentials). Set `ANALYSIS_ROOT` (see `analysis/00_config/00_paths.sh`) before running them.

Static dependency review found that an end-to-end rerun is NOT self-contained: 03F/03G reference `FAMILY_TREE_DIR`, which the released config does not define and the family-tree inputs are not bundled; 04A needs derived VIPDB inputs under `data/analysis_data/` that are not bundled. Most other analysis modules are path-redirected copies whose inputs live in the original HPC analysis tree (`HPC_ROOT`/`PLANTS_R1_ROOT`) and are not part of this release. These scripts are provided for methodological reference only. Nothing in this package was re-executed as a scientific analysis. See [external inputs](EXTERNAL_INPUTS.md).
