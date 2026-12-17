#!/usr/bin/env Rscript
# Figure 1a (v4) -- compact four-segment paper-style panel, drawn in R grid.
# Rebuilt to spec: short, clean, no decorative rules, no bullets, no poster look.
#  Segments: Data sources | Harmonization & curation |
#            Accession overlap in retained sequences | Final dataset
# Typography shared with b-f via 00_theme.R (8.2 / 6.8 pt, Helvetica only).
# Numbers read from data_panel; no recomputation.
lib <- Sys.getenv("RLIB", unset = "PLANTS_R1_ROOT/outputs/Figure1_v4/rlib")
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({library(grid); library(svglite)})

ROOT <- "PLANTS_R1_ROOT/outputs/Figure1_v4"
FIG <- file.path(ROOT, "figures")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
source(file.path(ROOT, "code", "00_theme.R"))

A_W <- 180
A_H <- 46                      # compressed (was 56)
mm <- function(x) grid::unit(x, "mm")

venn_dat <- read.delim(file.path(ROOT, "data_panel", "panelA_01_source_venn.tsv"),
                       stringsAsFactors = FALSE)
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
g  <- function(r, pattern) venn_dat$unique_sequence_n[grepl(pattern, venn_dat$region, fixed = TRUE)][1]
n_ncbi_only <- g(venn_dat, "NCBI Virus only")
n_shared    <- g(venn_dat, "shared")
n_vh_only   <- g(venn_dat, "Virus-Host DB only")
n_lf        <- g(venn_dat, "Land Flora")

tx <- function(label, x, y, size = FS_BODY, face = "plain", col = COL_BODY, just = "left") {
  grid::grid.text(label, x = mm(x), y = mm(y), just = just, check.overlap = FALSE,
                  gp = grid::gpar(fontfamily = FONT, fontsize = size, fontface = face,
                                  col = col, lineheight = 1.06))
}
# arrow drawn as a short rule + small head -> consistent in PDF/SVG/PNG, no glyph substitution
arrow <- function(x0, x1, y, col = COL_BLUE) {
  grid::grid.segments(x0 = mm(x0), y0 = mm(y), x1 = mm(x1), y1 = mm(y),
                      gp = grid::gpar(col = col, lwd = 0.55))
  grid::grid.polygon(x = mm(c(x1, x1 - 0.9, x1 - 0.9)),
                     y = mm(c(y, y + 0.52, y - 0.52)),
                     gp = grid::gpar(col = NA, fill = col))
}

draw_panel_a <- function(fresh = TRUE) {
  if (fresh) grid::grid.newpage()
  grid::pushViewport(grid::viewport(width = mm(A_W), height = mm(A_H)))
  grid::grid.rect(gp = grid::gpar(col = NA, fill = "white"))

  # ---- segment headings (sentence case, same style/size as b-f axis titles) --
  tx("Data sources",                               2.0, 42.0, FS_TITLE, "bold", COL_INK)
  tx("Harmonization & curation",                  38.0, 42.0, FS_TITLE, "bold", COL_INK)
  tx("Accession overlap in retained sequences",   85.0, 42.0, FS_TITLE, "bold", COL_INK)
  tx("Final dataset",                            148.0, 42.0, FS_TITLE, "bold", COL_INK)

  # ---- 1) Data sources: name + one very short grey note, no bullets ----------
  tx("NCBI Virus", 2.0, 34.0, FS_BODY, "bold", COL_BODY)
  tx("Virus & host sequences", 2.0, 30.5, FS_BODY, "plain", COL_SUB)
  tx("Virus-Host DB", 2.0, 23.5, FS_BODY, "bold", COL_BODY)
  tx("Curated virus-host links", 2.0, 20.0, FS_BODY, "plain", COL_SUB)
  tx("Land Flora RNA virome", 2.0, 13.0, FS_BODY, "bold", COL_BODY)
  tx("Plant RNA viromes", 2.0, 9.5, FS_BODY, "plain", COL_SUB)

  # ---- 2) Harmonization: compact horizontal arrow flow, 2 rows --------------
  # Row 1
  tx("Filtering", 38.0, 30.5, FS_BODY, "bold", COL_BODY)
  arrow(48.6, 51.6, 30.7)
  tx("Taxonomy", 52.2, 30.5, FS_BODY, "bold", COL_BODY)
  arrow(64.8, 67.8, 30.7)
  tx("Metadata", 68.4, 30.5, FS_BODY, "bold", COL_BODY)
  # Row 2 (continues the same flow)
  tx("Integration", 38.0, 20.5, FS_BODY, "bold", COL_BODY)
  arrow(51.0, 54.0, 20.7)
  tx("Curation", 54.6, 20.5, FS_BODY, "bold", COL_BODY)

  # ---- 3) Venn (visual balance first; NOT strict area-proportional) ---------
  # NCBI (large) and Virus-Host DB intersect; Land Flora is an independent circle.
  cy <- 23.0
  cx_n <- 103.0; r_n <- 11.0
  cx_v <- 112.0; r_v <- 9.0
  cx_l <- 133.0; r_l <- 7.0
  grid::grid.circle(x = mm(cx_n), y = mm(cy), r = mm(r_n),
                    gp = grid::gpar(col = COL_BLUE, lwd = 0.65, fill = V_FILL_A))
  grid::grid.circle(x = mm(cx_v), y = mm(cy), r = mm(r_v),
                    gp = grid::gpar(col = "#5B9BC4", lwd = 0.65,
                                    fill = grDevices::adjustcolor("#4DBBD5", alpha = 0.30)))
  grid::grid.circle(x = mm(cx_l), y = mm(cy), r = mm(r_l),
                    gp = grid::gpar(col = COL_GREY2, lwd = 0.65, fill = V_FILL_C))

  tx(fmt(n_ncbi_only), 98.2, cy, FS_BODY, "bold", COL_INK, "centre")
  tx(fmt(n_shared), 107.8, cy, FS_BODY, "bold", COL_INK, "centre")
  tx(fmt(n_vh_only), 119.2, cy, FS_BODY, "bold", COL_INK, "centre")
  tx(fmt(n_lf), cx_l, cy, FS_BODY, "bold", COL_INK, "centre")

  tx("NCBI Virus",    99.0, 36.0, FS_BODY, "plain", COL_SUB, "centre")
  tx("Virus-Host DB", 114.0, 33.0, FS_BODY, "plain", COL_SUB, "centre")
  tx("Land Flora",    cx_l,  31.5, FS_BODY, "plain", COL_SUB, "centre")

  # ---- 4) Final dataset: three numbers, identical visual hierarchy ----------
  tx(fmt(74603), 148.0, 34.5, FS_TITLE, "bold", COL_INK)
  tx("sequences", 148.0, 31.0, FS_BODY, "plain", COL_SUB)
  tx(fmt(77467), 148.0, 23.0, FS_TITLE, "bold", COL_INK)
  tx("virus-host association", 148.0, 19.5, FS_BODY, "plain", COL_SUB)
  tx("records", 148.0, 16.3, FS_BODY, "plain", COL_SUB)
  tx(fmt(11207), 148.0, 9.0, FS_TITLE, "bold", COL_INK)
  tx("VC80s", 148.0, 5.5, FS_BODY, "plain", COL_SUB)

  grid::popViewport()
  invisible(NULL)
}

export <- function() {
  svglite::svglite(file.path(FIG, "Figure1a_v4.svg"), width = A_W / 25.4, height = A_H / 25.4,
                   system_fonts = list(sans = FONT, Helvetica = FONT))
  draw_panel_a(); dev.off()
  grDevices::pdf(file.path(FIG, "Figure1a_v4.pdf"), width = A_W / 25.4, height = A_H / 25.4,
                 onefile = TRUE, bg = "white")
  draw_panel_a(); dev.off()
  grDevices::png(file.path(FIG, "Figure1a_v4_preview.png"),
                 width = round(A_W / 25.4 * 500), height = round(A_H / 25.4 * 500),
                 res = 500, bg = "white")
  draw_panel_a(); dev.off()
  cat("Figure 1a v4 exported; ", A_W, " x ", A_H, " mm\n", sep = "")
}
if (Sys.getenv("SKIP_EXPORT", unset = "0") != "1") export()
