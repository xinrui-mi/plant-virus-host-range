#!/usr/bin/env Rscript
# Compose six panels into one vector Figure 1 (final visual revision).
# NO a-f panel letters: labels are added by the author during final typesetting.
lib <- Sys.getenv("RLIB", unset = "PLANTS_R1_ROOT/outputs/Figure1_v4/rlib")
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({library(grid); library(svglite); library(ggplot2); library(scales); library(dplyr)})

ROOT <- "PLANTS_R1_ROOT/outputs/Figure1_v4"
FIG <- file.path(ROOT, "figures")
FONT <- "Helvetica"
A_H <- 46; BC_H <- 66; MAP_H <- 74; BOT_H <- 54
TOTAL_H <- A_H + BC_H + MAP_H + BOT_H
TOTAL_W <- 180

# load draw_panel_a() without exporting it again
Sys.setenv(SKIP_EXPORT = "1")
source(file.path(ROOT, "code", "02_plot_panelA.R"))
Sys.unsetenv("SKIP_EXPORT")
objs <- readRDS(file.path(FIG, "panel_objects.rds"))

vp <- function(x, y, w, h) {
  grid::pushViewport(grid::viewport(x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
                                    width = grid::unit(w, "mm"), height = grid::unit(h, "mm"),
                                    just = c("left", "bottom")))
}
draw_all <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(width = grid::unit(TOTAL_W, "mm"),
                                    height = grid::unit(TOTAL_H, "mm")))
  grid::grid.rect(gp = grid::gpar(col = NA, fill = "white"))

  # a (no letter)
  vp(0, TOTAL_H - A_H, TOTAL_W, A_H); draw_panel_a(fresh = FALSE); grid::popViewport()
  # b / c
  vp(0, TOTAL_H - A_H - BC_H, 90, BC_H); grid::grid.draw(ggplotGrob(objs$b)); grid::popViewport()
  vp(90, TOTAL_H - A_H - BC_H, 90, BC_H); grid::grid.draw(ggplotGrob(objs$c)); grid::popViewport()
  # d
  map_y <- BOT_H
  vp(0, map_y, TOTAL_W, MAP_H); grid::grid.draw(ggplotGrob(objs$d_map)); grid::popViewport()
  vp(0, map_y + 1.0, 40, 25); grid::grid.draw(ggplotGrob(objs$d_inset)); grid::popViewport()
  # e / f
  vp(0, 0, 70, BOT_H); grid::grid.draw(ggplotGrob(objs$e)); grid::popViewport()
  vp(70, 0, 110, BOT_H); grid::grid.draw(patchwork::patchworkGrob(objs$f)); grid::popViewport()
  grid::popViewport()
}

w_in <- TOTAL_W / 25.4; h_in <- TOTAL_H / 25.4
grDevices::pdf(file.path(FIG, "Figure1_v4.pdf"), width = w_in, height = h_in, bg = "white")
draw_all(); dev.off()
svglite::svglite(file.path(FIG, "Figure1_v4.svg"), width = w_in, height = h_in,
                 system_fonts = list(sans = FONT, Helvetica = FONT))
draw_all(); dev.off()
grDevices::png(file.path(FIG, "Figure1_v4_preview.png"),
               width = round(w_in * 300), height = round(h_in * 300), res = 300, bg = "white")
draw_all(); dev.off()
cat("Composite exported: ", TOTAL_W, " x ", TOTAL_H, " mm\n", sep = "")
