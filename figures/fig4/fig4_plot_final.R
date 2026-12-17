#!/usr/bin/env Rscript
# fig4_plot.R -- render Main Figure 4 and Supplementary Fig. S4 from the
# plot-ready TSVs produced by fig4_build_plot_data.R (R1 formal results).
#
# Structure, panel geometry, colour semantics and display rules are inherited
# verbatim from the original submission script:
#   04_Fig4_publication_plot.R  (+ 00_helpers.R / 00_plot_theme.R /
#   00_display_rules.R).  Typography is switched to the R1 Helvetica set in
#   code/00_theme_R1.R.  NO analysis, model fitting or resampling is performed.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(ggrepel)
})
options(stringsAsFactors = FALSE)
ggplot2::theme_set(theme_gray())

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
this_script <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)
} else normalizePath("fig4_plot.R", mustWork = TRUE)
SCRIPT_DIR <- dirname(this_script)
source(file.path(SCRIPT_DIR, "00_theme_R1.R"))  # FONT, FS_TITLE=8.2, FS_BODY=6.8

ROOT <- normalizePath(dirname(this_script), winslash = "/")  # figures/fig4; data lives here
OUT  <- ROOT
PDIR <- file.path(ROOT, "data", "plot")
FDIR <- ROOT  # final images beside the script
LDIR <- file.path(OUT, "logs")
for (d in c(FDIR, LDIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

lg <- file(file.path(LDIR, "fig4_plot.log"), open = "wt")
sink(lg, split = TRUE)
on.exit({ sink(); close(lg) }, add = TRUE)
cat("fig4_plot.R started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Font: ", FONT, " | title ", FS_TITLE, "pt | body ", FS_BODY, "pt\n", sep = "")
cat("R: ", R.version.string, "\n\n", sep = "")

# ---------------------------------------------------------------------------
# Typography / palette (R1 theme; two sizes only: 8.2 / 6.8 pt)
# ---------------------------------------------------------------------------
TEXT_NORMAL <- FS_TITLE   # 8.2
TEXT_SMALL  <- FS_BODY    # 6.8
FIG_FONT    <- FONT       # Helvetica

COL_A_VIRUS <- "#91CF60"  # legacy Fig.5 A: virus green (retained exactly)
COL_A_HOST  <- "#80B1D3"  # legacy Fig.5 A: host blue (retained exactly)
COL_B_LOW   <- "#F7FBFF"  # legacy Fig.5 B gradient (retained exactly)
COL_B_HIGH  <- "#08519C"
COL_BLUE    <- "#3182BD"  # S4a
D_COL_UNADJUSTED <- "#2F8FB3"
D_COL_ADJUSTED   <- "#E64B35"
S4_SUPPORT_COLS  <- c("#56B4E9", "#E69F00", "#009E73")  # S4b: blue/orange/green
S4_SUPPORT_SHAPES <- c(16, 17, 15)

DPI_OUT <- 700

PUB_THEME_R1 <- function() {
  theme_classic(base_size = TEXT_NORMAL, base_family = FIG_FONT) +
    theme(
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      axis.title = element_text(size = TEXT_NORMAL, face = "bold", colour = "black"),
      axis.text = element_text(size = TEXT_SMALL, face = "plain", colour = "black"),
      axis.line = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks = element_line(linewidth = 0.42, colour = "black"),
      axis.ticks.length = grid::unit(1.4, "mm"),
      legend.title = element_text(size = TEXT_SMALL, face = "bold", colour = "black"),
      legend.text = element_text(size = TEXT_SMALL, face = "plain", colour = "black"),
      legend.key = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = TEXT_NORMAL, face = "plain", colour = "black"),
      panel.grid = element_blank(), panel.border = element_blank(),
      plot.margin = margin(4, 5, 4, 5))
}
LEGACY_FIG5_THEME_R1 <- function() {
  theme_bw(base_size = TEXT_NORMAL, base_family = FIG_FONT) +
    theme(
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.24, colour = "grey88"),
      panel.border = element_rect(colour = "black", linewidth = 0.38, fill = NA),
      axis.title = element_text(size = TEXT_NORMAL, face = "bold", colour = "black"),
      axis.text = element_text(size = TEXT_SMALL, face = "plain", colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      strip.background = element_rect(fill = "grey94", colour = "grey45", linewidth = 0.28),
      strip.text = element_text(size = TEXT_SMALL, face = "bold", colour = "black"),
      legend.title = element_text(size = TEXT_SMALL, face = "bold", colour = "black"),
      legend.text = element_text(size = TEXT_SMALL, face = "plain", colour = "black"),
      legend.key.height = grid::unit(0.26, "cm"),
      legend.key.width = grid::unit(0.34, "cm"),
      legend.spacing.y = grid::unit(0.05, "cm"),
      plot.margin = margin(3, 3, 3, 3))
}

# ---------------------------------------------------------------------------
# Helpers copied verbatim from the original 00_helpers.R
# ---------------------------------------------------------------------------
auto_three_legend_breaks <- function(x) {
  x <- sort(unique(as.numeric(x[is.finite(x) & x > 0])))
  if (!length(x)) return(numeric())
  if (length(x) <= 3) return(x)
  q <- as.numeric(stats::quantile(x, probs = c(0.20, 0.55, 0.90), names = FALSE, type = 7))
  br <- unique(signif(q, 1)); br <- br[br >= min(x) & br <= max(x)]
  if (length(br) < 3) {
    q2 <- unique(round(as.numeric(stats::quantile(x, probs = c(0.15, 0.50, 0.95), names = FALSE, type = 7))))
    br <- unique(c(br, q2[q2 >= min(x) & q2 <= max(x)]))
  }
  br <- sort(unique(br))
  if (length(br) > 3) br <- br[round(seq(1, length(br), length.out = 3))]
  br
}
# Display-only transform: compress breadth below the official cutoff.
focus_above_cutoff_trans <- function(cutoff, lower_slope = 0.50) {
  if (!is.finite(cutoff) || cutoff <= 0) stop("focus_above_cutoff_trans needs a positive cutoff")
  forward <- function(x) { x <- as.numeric(x)
    ifelse(x <= cutoff, x * lower_slope, cutoff * lower_slope + (x - cutoff)) }
  inverse <- function(y) { y <- as.numeric(y); hinge <- cutoff * lower_slope
    ifelse(y <= hinge, y / lower_slope, cutoff + (y - hinge)) }
  scales::trans_new(name = paste0("focus_above_", format(cutoff, trim = TRUE)),
                    transform = forward, inverse = inverse, domain = c(0, Inf))
}
log_tick_labels <- function(x) {
  x <- as.numeric(x)
  vapply(x, function(z) {
    if (!is.finite(z)) return("")
    if (z < 1) formatC(z, format = "f", digits = 1)
    else format(round(z), scientific = FALSE, trim = TRUE, big.mark = ",")
  }, character(1))
}
rd <- function(f) fread(f, sep = "\t", showProgress = FALSE)

# ---------------------------------------------------------------------------
# Read plot-ready TSVs + official thresholds
# ---------------------------------------------------------------------------
a_edges <- rd(file.path(PDIR, "fig4_panelA_edges.tsv"))
a_virus <- rd(file.path(PDIR, "fig4_panelA_nodes_virus.tsv"))
a_host  <- rd(file.path(PDIR, "fig4_panelA_nodes_host.tsv"))
b_comp  <- rd(file.path(PDIR, "fig4_panelB.tsv"))
c_dat   <- rd(file.path(PDIR, "fig4_panelC.tsv"))
c_pal   <- rd(file.path(PDIR, "fig4_panelC_palette.tsv"))
d_dat   <- rd(file.path(PDIR, "fig4_panelD.tsv"))
cand    <- rd(file.path(PDIR, "fig4_candidates.tsv"))
kn      <- rd(file.path(PDIR, "fig4_key_numbers.tsv"))
kv      <- setNames(kn$value, kn$key)
breadth_cutoff <- kv[["host_breadth_cutoff"]]
bridge_cutoff  <- kv[["bridge_cutoff"]]
support_cutoff <- kv[["support_cutoff"]]

family_cols_C <- setNames(c_pal$colour, c_pal$family)
candidate_families <- setdiff(names(family_cols_C), "Other")

cat("Official cutoffs: breadth=", breadth_cutoff, " bridge=", bridge_cutoff,
    " support=", support_cutoff, "\n", sep = "")
cat("Candidates: ", nrow(cand), "; Panel A edges: ", nrow(a_edges),
    "; Panel B rows: ", nrow(b_comp), "\n", sep = "")

# geometry (verbatim from original 04_Fig4_publication_plot.R)
MAIN_WIDTH_MM  <- 190
TOP_HEIGHT_MM  <- 64
BOTTOM_HEIGHT_MM <- 68
TOP_WIDTHS_MM   <- c(100, 90)
BOTTOM_WIDTHS_MM <- c(100, 90)

save_plot_all_formats <- function(plot_obj, filename_base, width_mm, height_mm,
                                  out_dir = FDIR, dpi = DPI_OUT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  w <- width_mm / 25.4; h <- height_mm / 25.4
  ggsave(file.path(out_dir, paste0(filename_base, ".svg")), plot_obj,
         width = w, height = h, units = "in", device = "svg", bg = "white", limitsize = FALSE)
  # Base pdf device (cairo unavailable here: no X11 libs); Helvetica is native Type1.
  ggsave(file.path(out_dir, paste0(filename_base, ".pdf")), plot_obj,
         width = w, height = h, units = "in", device = "pdf", bg = "white", limitsize = FALSE)
  # Export PNG at EXACT target pixel dimensions (5236 x 3638 at 700 dpi).
  # Aspect is identical to the 190 x 132 mm vector page (sub-pixel rounding).
  ggsave(file.path(out_dir, paste0(filename_base, ".png")), plot_obj,
         width = 5236, height = 3638, units = "px", dpi = dpi,
         device = ragg::agg_png, bg = "white", limitsize = FALSE)
  ggsave(file.path(out_dir, paste0(filename_base, ".tiff")), plot_obj,
         width = w, height = h, units = "in", dpi = dpi,
         device = ragg::agg_tiff, compression = "lzw", bg = "white", limitsize = FALSE)
}

# ============================================================
# A. Virus-GENUS x HOST-FAMILY bipartite network (R1 formal units)
# ============================================================
node_breaks_A <- auto_three_legend_breaks(c(a_virus$total_weight, a_host$total_weight))
pA <- ggplot() +
  geom_curve(
    data = a_edges,
    aes(x = x_from, y = y_from, xend = x_to, yend = y_to, linewidth = weight, alpha = weight),
    curvature = 0.15, colour = "grey35") +
  geom_point(data = a_virus, aes(x = x, y = y, size = total_weight),
             shape = 21, fill = COL_A_VIRUS, colour = "black", stroke = 0.35) +
  geom_point(data = a_host, aes(x = x, y = y, size = total_weight),
             shape = 21, fill = COL_A_HOST, colour = "black", stroke = 0.35) +
  geom_text(data = a_virus, aes(x = 0.71, y = y, label = virus_genus),
            hjust = 1, family = FIG_FONT, fontface = "italic", size = TEXT_SMALL / .pt) +
  geom_text(data = a_host, aes(x = 2.91, y = y, label = host_family),
            hjust = 0, family = FIG_FONT, size = TEXT_SMALL / .pt) +
  scale_size_continuous(name = "Node strength", range = c(2.10, 5.35), breaks = node_breaks_A) +
  scale_linewidth_continuous(name = "Link support", range = c(0.22, 1.55), breaks = pretty_breaks(n = 3)) +
  scale_alpha_continuous(range = c(0.22, 0.78), guide = "none") +
  scale_x_continuous(limits = c(-0.58, 4.12), breaks = c(0.84, 2.78),
                     labels = c("Virus genera", "Host families"), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.07))) +
  guides(
    linewidth = guide_legend(order = 1, override.aes = list(alpha = 0.72),
                             keyheight = grid::unit(3.6, "mm"), keywidth = grid::unit(8.0, "mm")),
    size = guide_legend(order = 2, override.aes = list(fill = "white", colour = "black", stroke = 0.25),
                        keyheight = grid::unit(4.0, "mm"), keywidth = grid::unit(7.8, "mm"),
                        label.position = "right", label.hjust = 0)) +
  labs(x = NULL, y = NULL) +
  LEGACY_FIG5_THEME_R1() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = TEXT_NORMAL, face = "bold"),
    axis.title.x = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.38),
    legend.position = "right", legend.box = "vertical",
    legend.spacing.y = grid::unit(0.12, "cm"),
    legend.key.height = grid::unit(0.27, "cm"), legend.key.width = grid::unit(0.46, "cm"),
    legend.title = element_text(size = TEXT_SMALL, face = "bold"),
    legend.text = element_text(size = TEXT_SMALL, vjust = 0.5),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0.8, 0),
    plot.margin = margin(4, 10, 4, 10)) +
  coord_cartesian(clip = "off")

# ============================================================
# B. Module composition bubble (top 8 modules)
# ============================================================
b_comp[, module_display := factor(module_display)]
b_comp[, component_type := factor(component_type, levels = c("Virus family", "Host order"))]
component_order <- b_comp[, .(total = sum(n)), by = .(component_type, component)][order(component_type, total)]
b_comp[, component_plot := factor(component, levels = unique(component_order$component))]
virus_family_components_B <- unique(as.character(b_comp[component_type == "Virus family", component]))
taxon_axis_labels_B <- function(x) {
  lab <- ifelse(x %in% virus_family_components_B,
                paste0("italic('", x, "')"), paste0("plain('", x, "')"))
  parse(text = lab)
}
pB <- ggplot(b_comp, aes(x = module_display, y = component_plot)) +
  geom_point(aes(size = n, fill = prop), shape = 21, colour = "grey25", stroke = 0.25) +
  facet_grid(component_type ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(name = "Number of nodes", range = c(0.68, 2.90), breaks = pretty_breaks(n = 3)) +
  guides(size = guide_legend(title.position = "top",
                             keyheight = grid::unit(2.9, "mm"), keywidth = grid::unit(3.1, "mm"))) +
  scale_fill_gradient(name = "Proportion\nwithin module", low = COL_B_LOW, high = COL_B_HIGH,
                      labels = percent_format(accuracy = 1),
                      guide = guide_colorbar(title.position = "top",
                                             barheight = grid::unit(9.0, "mm"),
                                             barwidth = grid::unit(1.8, "mm"))) +
  scale_y_discrete(labels = taxon_axis_labels_B, expand = expansion(add = c(0.85, 1.15))) +
  labs(x = "Network module", y = NULL) +
  LEGACY_FIG5_THEME_R1() +
  theme(
    panel.grid.major = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5, size = TEXT_SMALL),
    axis.text.y = element_text(size = TEXT_SMALL, face = "plain", margin = margin(r = 2)),
    legend.position = "right",
    legend.title = element_text(size = TEXT_SMALL, face = "bold", lineheight = 0.92),
    legend.text = element_text(size = TEXT_SMALL),
    legend.key.height = grid::unit(0.10, "cm"), legend.key.width = grid::unit(0.15, "cm"),
    legend.spacing.y = grid::unit(0.020, "cm"), legend.spacing.x = grid::unit(0.015, "cm"),
    legend.box.spacing = grid::unit(2.8, "mm"),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
    plot.margin = margin(5.5, 0, 5.5, 5.5, unit = "pt"),
    axis.title.x = element_text(size = TEXT_NORMAL, face = "bold"))

# ============================================================
# C. Breadth x bridge scatter with official threshold lines
# ============================================================
c_dat[, virus_family_plot := factor(virus_family_plot, levels = names(family_cols_C))]
label_tbl_C <- c_dat[plot_label != ""][order(-host_family_breadth, -bridge_score, -vc80_support)]
size_breaks_C <- auto_three_legend_breaks(label_tbl_C$vc80_support)
x_breaks_C <- unique(c(1, 20, breadth_cutoff, 50, max(c_dat[candidate == TRUE, host_family_breadth], na.rm = TRUE)))
cat("Panel C VC80 legend breaks: ", paste(size_breaks_C, collapse = ", "), "\n", sep = "")
cat("Panel C breadth-axis breaks: ", paste(x_breaks_C, collapse = ", "), "\n", sep = "")

pC <- ggplot(c_dat, aes(x = host_family_breadth, y = bridge_score)) +
  geom_vline(xintercept = breadth_cutoff, linetype = "dashed", colour = "grey45", linewidth = 0.40) +
  geom_hline(yintercept = bridge_cutoff, linetype = "dashed", colour = "grey45", linewidth = 0.40) +
  geom_point(data = c_dat[candidate == FALSE], aes(size = vc80_support, fill = virus_family_plot),
             shape = 21, colour = "black", alpha = 0.28, stroke = 0.14) +
  geom_point(data = c_dat[candidate == TRUE], aes(size = vc80_support, fill = virus_family_plot),
             shape = 21, colour = "black", alpha = 0.96, stroke = 0.38) +
  ggrepel::geom_text_repel(
    data = label_tbl_C, aes(label = plot_label),
    family = FIG_FONT, fontface = "italic", size = TEXT_SMALL / .pt,
    box.padding = 0.38, point.padding = 0.22,
    segment.size = 0.18, segment.color = "grey58",
    min.segment.length = 0, force = 2.6, force_pull = 0.55,
    max.time = 5, max.iter = 30000, seed = 20260818L,
    max.overlaps = Inf, show.legend = FALSE) +
  scale_fill_manual(values = family_cols_C, name = "Virus family",
                    breaks = candidate_families,
                    labels = function(x) parse(text = paste0("italic('", x, "')")), drop = FALSE) +
  scale_size_continuous(name = "VC80 support", range = c(1.0, 4.4), trans = "sqrt",
                        breaks = size_breaks_C, labels = label_comma()) +
  scale_x_continuous(trans = focus_above_cutoff_trans(breadth_cutoff, lower_slope = 0.50),
                     breaks = x_breaks_C, labels = label_comma(),
                     expand = expansion(mult = c(0.025, 0.48))) +
  guides(
    fill = guide_legend(order = 1, ncol = 1, byrow = TRUE, override.aes = list(size = 2.05, alpha = 1),
                        keyheight = grid::unit(2.15, "mm"), keywidth = grid::unit(2.65, "mm"),
                        title.position = "top", label.position = "right", label.hjust = 0),
    size = guide_legend(order = 2, ncol = 1, byrow = TRUE,
                        override.aes = list(fill = "white", alpha = 1, colour = "black", stroke = 0.25),
                        keyheight = grid::unit(4.0, "mm"), keywidth = grid::unit(5.4, "mm"),
                        title.position = "top", label.position = "right", label.hjust = 0)) +
  labs(x = "Host family breadth", y = "Network bridge score") +
  coord_cartesian(clip = "off") + LEGACY_FIG5_THEME_R1() +
  theme(
    panel.grid.minor = element_blank(), legend.position = "right",
    legend.box = "vertical", legend.direction = "vertical",
    legend.spacing.y = grid::unit(0.10, "cm"), legend.spacing.x = grid::unit(0.02, "cm"),
    legend.key.height = grid::unit(0.16, "cm"), legend.key.width = grid::unit(0.26, "cm"),
    legend.title = element_text(size = TEXT_SMALL, face = "bold"),
    legend.text = element_text(size = TEXT_SMALL, margin = margin(l = 0.2)),
    legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 1.2, 2),
    axis.text.x = element_text(size = TEXT_SMALL, margin = margin(t = 1)))

# ============================================================
# D. Documented vector relationship: unadjusted vs adjusted OR
# ============================================================
d_dat[, adjustment := factor(adjustment, levels = c("VC80 support", "Sequence count"))]
d_x_min <- min(c(1, d_dat$lo), na.rm = TRUE)
d_x_max <- max(c(1, d_dat$hi), na.rm = TRUE)
d_x_limits <- c(max(0.2, d_x_min * 0.75), d_x_max * 1.20)
pD <- ggplot(d_dat, aes(x = OR, y = y, colour = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.40, colour = "grey45") +
  geom_segment(aes(x = lo, xend = hi, y = y, yend = y), linewidth = 0.65) +
  geom_segment(aes(x = lo, xend = lo, y = y - 0.055, yend = y + 0.055), linewidth = 0.65) +
  geom_segment(aes(x = hi, xend = hi, y = y - 0.055, yend = y + 0.055), linewidth = 0.65) +
  geom_point(size = 3.0) +
  facet_wrap(~adjustment, nrow = 1) +
  scale_colour_manual(values = c("Unadjusted" = D_COL_UNADJUSTED, "Adjusted" = D_COL_ADJUSTED),
                      guide = "none") +
  scale_y_continuous(limits = c(0.65, 2.35), breaks = c(1, 2), labels = c("Adjusted", "Unadjusted"),
                     expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_log10(breaks = c(0.5, 1, 10, 100, 1000), labels = log_tick_labels) +
  coord_cartesian(xlim = d_x_limits, clip = "on") +
  labs(x = "Odds ratio for documented vector relationships", y = NULL) +
  PUB_THEME_R1() +
  theme(
    strip.background = element_rect(fill = "grey94", colour = "grey65", linewidth = 0.25),
    strip.text = element_text(size = TEXT_SMALL, face = "bold"),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.25),
    panel.grid.major.y = element_blank(),
    axis.line.y = element_blank(), axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = TEXT_SMALL),
    axis.title.x = element_text(size = TEXT_NORMAL, face = "bold"),
    panel.spacing.x = grid::unit(5.0, "mm"), plot.margin = margin(5.5, 5.5, 5.5, 5.5, unit = "pt"))

# ============================================================
# Main 2x2 assembly (wrap_elements(full=...) as in original)
# ============================================================
top_row <- patchwork::wrap_plots(
  list(patchwork::wrap_elements(full = pA), patchwork::wrap_elements(full = pB)),
  ncol = 2, widths = TOP_WIDTHS_MM)
bottom_row <- patchwork::wrap_plots(
  list(patchwork::wrap_elements(full = pC), patchwork::wrap_elements(full = pD)),
  ncol = 2, widths = BOTTOM_WIDTHS_MM)
main_fig <- patchwork::wrap_plots(
  list(patchwork::wrap_elements(full = top_row), patchwork::wrap_elements(full = bottom_row)),
  ncol = 1, heights = c(TOP_HEIGHT_MM, BOTTOM_HEIGHT_MM))

save_plot_all_formats(main_fig, "Figure4", MAIN_WIDTH_MM, TOP_HEIGHT_MM + BOTTOM_HEIGHT_MM)
cat("Main figure geometry (mm): ", MAIN_WIDTH_MM, " x ",
    TOP_HEIGHT_MM + BOTTOM_HEIGHT_MM, "\n", sep = "")

# ============================================================

cat("\nfig4 main-only (700 dpi) completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
