#!/usr/bin/env Rscript
# Render Main Fig.3 and Fig.S3 from plot-ready TSVs.
# Structure, layout and colour semantics inherited from the original
# 03_Fig3_publication_plot.R; typography switched to the R1 Helvetica set.
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
options(stringsAsFactors = FALSE)

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
this_script <- if (length(file_arg) > 0) {
  normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)
} else normalizePath("plot_fig3_s3.R", mustWork = TRUE)
SCRIPT_DIR <- dirname(this_script)
source(file.path(SCRIPT_DIR, "00_theme_R1.R"))

ROOT <- "PLANTS_R1_ROOT"
OUT  <- file.path(ROOT, "outputs/Figure3_R1_final_20261215")
PDIR <- file.path(OUT, "data/plot")
FDIR <- file.path(OUT, "figures")
PANEL_DIR <- file.path(FDIR, "panels")
LDIR <- file.path(OUT, "logs")
for (d in c(FDIR, PANEL_DIR, LDIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

lg <- file(file.path(LDIR, "plot_fig3_s3.log"), open = "wt")
sink(lg, split = TRUE)
on.exit({ sink(); close(lg) }, add = TRUE)
cat("plot_fig3_s3.R started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
cat("Font: ", FONT, " | axis/title ", FS_TITLE, "pt | body/tick ", FS_BODY, "pt\n", sep = "")

# ---------------------------------------------------------------------------
# Typography / palette / geometry (values copied from original display rules)
# ---------------------------------------------------------------------------
FIG_FONT <- FONT
TEXT_NORMAL <- FS_TITLE
TEXT_SMALL  <- FS_BODY
LINE_THIN   <- 0.28
DPI_OUT     <- 600

MAIN_WIDTH_MM <- 180
A_HEIGHT_MM   <- 52
BC_HEIGHT_MM  <- 58
D_HEIGHT_MM   <- 62
MAIN_HEIGHT_MM <- A_HEIGHT_MM + BC_HEIGHT_MM + D_HEIGHT_MM
BC_WIDTHS_MM  <- c(80, 100)
SUPP_WIDTH_MM <- 180
SA_HEIGHT_MM  <- 70
SB_HEIGHT_MM  <- 94
SUPP_HEIGHT_MM <- SA_HEIGHT_MM + SB_HEIGHT_MM

COL_BLUE_DARK <- "#2F8FB3"
COL_ORANGE    <- "#E64B35"
COL_BLUE      <- "#4DBBD5"
COL_GREY      <- "#9A9A9A"
COL_GREY_DARK <- "#6F6F6F"

SEQ_COLS <- c("Absent" = COL_GREY, "Present" = COL_BLUE_DARK)
MODE_COLS <- c(
  "Non-persistent" = "#D95F02",
  "Semi-persistent" = "#E6AB02",
  "Persistent non-propagative" = "#7E6148",
  "Persistent propagative" = "#1B9E77"
)
ASSOC_COLS <- c(
  "Arthropod-associated sequence evidence" = COL_BLUE,
  "Documented vector relationship" = COL_ORANGE,
  MODE_COLS
)
DOCUMENTED_MODE_LEVELS <- names(MODE_COLS)

theme_publication <- function() {
  theme_classic(base_size = TEXT_NORMAL, base_family = FIG_FONT) +
    theme(
      text = element_text(colour = "black", family = FIG_FONT),
      axis.title = element_text(size = TEXT_NORMAL, face = "bold"),
      axis.text = element_text(size = TEXT_SMALL, colour = "grey15"),
      legend.title = element_text(size = TEXT_SMALL, face = "bold"),
      legend.text = element_text(size = TEXT_SMALL),
      strip.background = element_rect(
        fill = "grey96", colour = "grey82", linewidth = LINE_THIN
      ),
      strip.text = element_text(size = TEXT_SMALL, face = "bold"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.22),
      panel.grid.major.x = element_line(colour = "grey94", linewidth = 0.20),
      panel.grid.minor = element_blank(),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_plot_all_formats <- function(plot_obj, filename_base, width_mm, height_mm, out_dir, dpi = DPI_OUT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  ggsave(file.path(out_dir, paste0(filename_base, ".svg")),
         plot_obj, width = w, height = h, units = "in",
         device = "svg", bg = "white", limitsize = FALSE)
  # Base pdf device (cairo is unavailable in this environment: no X11 libs).
  ggsave(file.path(out_dir, paste0(filename_base, ".pdf")),
         plot_obj, width = w, height = h, units = "in",
         device = "pdf", bg = "white", limitsize = FALSE)
  ggsave(file.path(out_dir, paste0(filename_base, ".png")),
         plot_obj, width = w, height = h, units = "in",
         dpi = dpi, device = ragg::agg_png, bg = "white", limitsize = FALSE)
  ggsave(file.path(out_dir, paste0(filename_base, ".tiff")),
         plot_obj, width = w, height = h, units = "in",
         dpi = dpi, device = ragg::agg_tiff,
         compression = "lzw", bg = "white", limitsize = FALSE)
}

rd <- function(f) readr::read_tsv(f, show_col_types = FALSE, progress = FALSE)

# ---------------------------------------------------------------------------
# Panel A: grouped lollipop. Two source groups remain visually distinct:
# arthropod-associated SEQUENCE evidence vs VIP-DB DOCUMENTED vector evidence.
# ---------------------------------------------------------------------------
A_dat <- rd(file.path(PDIR, "fig3_panelA.tsv"))
# ASCII-only display label avoids non-ASCII substitution in the base PDF device.
A_dat$row <- gsub("\u2013", "-", A_dat$row)
A_brackets <- tibble(
  x = c(0.60, 0.60), x_tip = c(0.67, 0.67),
  y_top = c(8.25, 2.75), y_bot = c(5.75, 0.15),
  y_mid = c((8.25 + 5.75) / 2, (2.75 + 0.15) / 2)
)
A_group_text <- tibble(
  x = c(0.42, 0.42), y = c(7.0, 1.45),
  label = c("Arthropod-associated\nsequence evidence",
            "VIP-DB documented\nvector evidence")
)
A_leaders <- tibble(x = c(0.45, 0.45), xend = c(0.57, 0.57),
                    y = A_brackets$y_mid, yend = A_brackets$y_mid)
A_row_labels <- A_dat |>
  transmute(row, y, label_colour, label_face)

pA_info <- ggplot() +
  geom_text(
    data = A_group_text, aes(x = x, y = y, label = label), inherit.aes = FALSE,
    hjust = 1, family = FIG_FONT, size = TEXT_NORMAL / .pt,
    fontface = "bold", lineheight = 0.92, colour = "grey18"
  ) +
  geom_segment(data = A_leaders, aes(x = x, xend = xend, y = y, yend = yend),
               inherit.aes = FALSE, linewidth = LINE_THIN, colour = "grey55", lineend = "round") +
  geom_segment(data = A_brackets, aes(x = x, xend = x, y = y_bot, yend = y_top),
               inherit.aes = FALSE, linewidth = LINE_THIN, colour = "grey55", lineend = "round") +
  geom_segment(data = A_brackets, aes(x = x, xend = x_tip, y = y_top, yend = y_top),
               inherit.aes = FALSE, linewidth = LINE_THIN, colour = "grey55", lineend = "round") +
  geom_segment(data = A_brackets, aes(x = x, xend = x_tip, y = y_bot, yend = y_bot),
               inherit.aes = FALSE, linewidth = LINE_THIN, colour = "grey55", lineend = "round") +
  geom_text(
    data = A_row_labels,
    aes(x = 0.985, y = y, label = row, colour = label_colour, fontface = label_face),
    inherit.aes = FALSE, hjust = 1, family = FIG_FONT, size = TEXT_SMALL / .pt,
    lineheight = 0.92, show.legend = FALSE
  ) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(-0.35, 8.75), breaks = NULL, expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = FIG_FONT) +
  theme(plot.margin = margin(6, 6, 4, 6))

pA_data <- ggplot(A_dat, aes(x = count, y = y, colour = colour_key)) +
  geom_segment(aes(x = 0, xend = count, yend = y), linewidth = 0.80, lineend = "round") +
  geom_point(size = 2.45) +
  geom_text(aes(x = count + 14, label = scales::comma(count)),
            hjust = 0, family = FIG_FONT, size = TEXT_SMALL / .pt,
            colour = "grey18", show.legend = FALSE) +
  scale_colour_manual(values = c(ASSOC_COLS, "S0–S2 union" = COL_BLUE_DARK), guide = "none") +
  scale_x_continuous(limits = c(0, 450), breaks = c(0, 150, 300, 450),
                     labels = label_comma(), expand = expansion(mult = c(0, 0.04))) +
  scale_y_continuous(limits = c(-0.35, 8.75), breaks = NULL, expand = expansion(mult = c(0, 0))) +
  labs(x = "Virus TaxIDs", y = NULL) +
  theme_publication() +
  theme(
    panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.20),
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.line.x = element_line(colour = "black", linewidth = 0.40),
    axis.line.y = element_line(colour = "black", linewidth = 0.40),
    plot.margin = margin(6, 8, 4, 0)
  )
# --- Panel A inset: two-set Venn (Virus TaxID units) -----------------------
# Sequence-evidence set and VIP-DB documented-vector set, from the single
# authoritative TaxID-level membership table 04B/04 (5,308 TaxIDs).
# 259 sequence-only / 60 shared / 348 VIPDB-only; set totals 319 / 408.
V_dat <- rd(file.path(PDIR, "fig3_panelA_venn.tsv"))
Vv <- setNames(as.numeric(V_dat$count), V_dat$set)
stopifnot(
  Vv[["sequence_only"]] + Vv[["shared"]] == Vv[["sequence_total"]],
  Vv[["vipdb_only"]] + Vv[["shared"]] == Vv[["vipdb_total"]]
)
venn_circle <- function(cx, cy, r, n = 200) {
  th <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(th), y = cy + r * sin(th))
}
vcL <- venn_circle(-0.45, 0.05, 1.00)
vcR <- venn_circle( 0.45, 0.05, 1.00)
pA_venn <- ggplot() +
  geom_polygon(data = vcL, aes(x, y), fill = COL_BLUE_DARK, alpha = 0.28,
               colour = COL_BLUE_DARK, linewidth = 0.55) +
  geom_polygon(data = vcR, aes(x, y), fill = COL_ORANGE, alpha = 0.24,
               colour = COL_ORANGE, linewidth = 0.55) +
  annotate("text", x = -0.88, y = 0.10, label = scales::comma(Vv[["sequence_only"]]),
           family = FIG_FONT, size = TEXT_SMALL / .pt, colour = COL_BLUE_DARK, fontface = "bold") +
  annotate("text", x =  0.00, y = 0.10, label = scales::comma(Vv[["shared"]]),
           family = FIG_FONT, size = TEXT_SMALL / .pt, colour = "grey15", fontface = "bold") +
  annotate("text", x =  0.88, y = 0.10, label = scales::comma(Vv[["vipdb_only"]]),
           family = FIG_FONT, size = TEXT_SMALL / .pt, colour = COL_ORANGE, fontface = "bold") +
  annotate("text", x = -0.88, y = -0.30, label = "only",
           family = FIG_FONT, size = TEXT_SMALL / .pt - 0.7, colour = "grey35") +
  annotate("text", x =  0.00, y = -0.30, label = "shared",
           family = FIG_FONT, size = TEXT_SMALL / .pt - 0.7, colour = "grey35") +
  annotate("text", x =  0.88, y = -0.30, label = "only",
           family = FIG_FONT, size = TEXT_SMALL / .pt - 0.7, colour = "grey35") +
  annotate("text", x = -0.66, y = 1.20,
           label = paste0("Sequence\n(", scales::comma(Vv[["sequence_total"]]), ")"),
           family = FIG_FONT, size = TEXT_SMALL / .pt - 0.4, colour = COL_BLUE_DARK,
           fontface = "bold", lineheight = 0.92) +
  annotate("text", x = 0.66, y = 1.20,
           label = paste0("VIP-DB\n(", scales::comma(Vv[["vipdb_total"]]), ")"),
           family = FIG_FONT, size = TEXT_SMALL / .pt - 0.4, colour = COL_ORANGE,
           fontface = "bold", lineheight = 0.92) +
  coord_fixed(xlim = c(-1.52, 1.52), ylim = c(-1.02, 1.55)) +
  theme_void(base_family = FIG_FONT) +
  theme(plot.margin = margin(2, 2, 2, 2))

pA <- pA_info + pA_data + pA_venn + plot_layout(widths = c(80, 84, 50))

# ---------------------------------------------------------------------------
# Panel B: OR forest, unadjusted (blue) vs final formal adjusted (orange).
# ---------------------------------------------------------------------------
B_dat <- rd(file.path(PDIR, "fig3_panelB.tsv"))
# Three Firth models (M0 -> M1 -> M2). "|" in the table marks a display line break.
B_dat$model_display <- gsub("\\|", "\n", B_dat$model_display)
# ggplot places factor level 1 at the bottom: M2 bottom, M0 top.
B_lev <- c(
  "Adjusted for VC80 support\nand virus family",
  "Adjusted for VC80\nsupport",
  "Unadjusted"
)
B_dat$model_display <- factor(B_dat$model_display, levels = B_lev)
B_dat$or_label <- label_number(accuracy = 0.01)(B_dat$odds_ratio)
# M0/M1 share the blue family; M2 uses the orange emphasis colour.
B_cols <- c("M0" = COL_BLUE, "M1" = COL_BLUE_DARK, "M2" = COL_ORANGE)
pB <- ggplot(B_dat, aes(x = odds_ratio, y = model_display, colour = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey70", linewidth = 0.34) +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), orientation = "y",
                width = 0.14, linewidth = 0.58, lineend = "round") +
  geom_point(size = 2.10) +
  geom_text(aes(x = ci_high * 1.09, y = model_display, label = or_label),
            hjust = 0, family = FIG_FONT, size = TEXT_SMALL / .pt - 0.5,
            colour = "grey20", show.legend = FALSE) +
  scale_colour_manual(values = B_cols, guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8), labels = label_number(accuracy = 0.1),
                expand = expansion(mult = c(0.10, 0.22))) +
  labs(x = "Odds ratio (95% CI)", y = NULL) +
  theme_publication() +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = TEXT_SMALL, lineheight = 0.92),
        plot.margin = margin(6, 4, 4, 2))

# ---------------------------------------------------------------------------
# Panel C: submission-style appearance restored per author request.
# Smooth lines = logistic predictions from R1 formal Table 14 coefficients
# (interaction model; see fig3_panelC_crestored.tsv, kind="pred"). Observed
# sharing proportions (Table 13) overlaid as points (kind="obs", sharing>0).
# Axes restored to submission labels. No CI band, no significance annotation.
# ---------------------------------------------------------------------------
C_all <- rd(file.path(PDIR, "fig3_panelC_crestored.tsv"))
C_all$taxonomy_distance <- as.numeric(C_all$taxonomy_distance)
C_all$sharing_probability <- as.numeric(C_all$sharing_probability)
C_all$group <- factor(C_all$group, levels = c("Absent", "Present"))
C_pred <- C_all |> filter(kind == "pred")
C_obs  <- C_all |> filter(kind == "obs")
C_xbrk <- sort(unique(as.numeric(C_obs$taxonomy_distance)))
pC <- ggplot() +
  geom_line(data = C_pred, aes(x = taxonomy_distance, y = sharing_probability, colour = group),
            linewidth = 0.92) +
  geom_point(data = C_obs, aes(x = taxonomy_distance, y = sharing_probability, colour = group),
             size = 2.05) +
  scale_colour_manual(values = SEQ_COLS,
                      name = "Arthropod-associated sequence evidence") +
  guides(colour = guide_legend(title.position = "left", nrow = 1, byrow = TRUE)) +
  scale_x_continuous(breaks = C_xbrk,
                     expand = expansion(mult = c(0.015, 0.02))) +
  scale_y_log10(
    labels = function(x) {
      p <- x * 100
      ifelse(p >= 1, paste0(formatC(p, format = "f", digits = 0), "%"),
             ifelse(p >= 0.1, paste0(formatC(p, format = "f", digits = 1), "%"),
                    paste0(formatC(p, format = "f", digits = 2), "%")))
    },
    breaks = scales::breaks_log(n = 5),
    expand = expansion(mult = c(0.03, 0.08))
  ) +
  labs(x = "Host taxonomic distance",
       y = "Virus sharing probability (%)") +
  theme_publication() +
  theme(
    legend.position = "top", legend.direction = "horizontal",
    legend.justification = "left", legend.box = "horizontal",
    legend.box.just = "left", legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.key.height = grid::unit(8, "pt"), legend.key.width = grid::unit(11, "pt"),
    legend.spacing.x = grid::unit(2, "pt"),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.20),
    plot.margin = margin(6, 4, 4, 4)
  )

# ---------------------------------------------------------------------------
# Panel D: documented-vector ecology, four 04D M2 adjusted contrasts tagged
# short-/long-retention; no pooled between-mode effect is created.
# ---------------------------------------------------------------------------
OUTCOMES_KEEP <- c("Host family breadth", "Maximum host taxonomic distance", "Country breadth")
MAIN_OUTCOME_LABELS <- c(
  "Host family breadth Rate ratio",
  "Maximum host distance Difference",
  "Country breadth Rate ratio"
)
D_dat <- rd(file.path(PDIR, "fig3_panelD.tsv"))
D_dat$outcome_short <- factor(as.character(D_dat$outcome_short),
                              levels = MAIN_OUTCOME_LABELS)
null_df_D <- D_dat |> distinct(outcome_short, null_value)
y_breaks_D <- c(6, 4, 3, 2, 1)
y_labels_D <- c(
  "Documented vector\nrelationship",
  "Non-persistent",
  "Semi-persistent",
  "Persistent non-propagative",
  "Persistent propagative"
)
pD <- ggplot(D_dat, aes(x = effect, y = y, colour = colour_key)) +
  geom_vline(data = null_df_D, aes(xintercept = null_value), inherit.aes = FALSE,
             linetype = "dashed", colour = "grey72", linewidth = 0.34) +
  geom_hline(yintercept = 5, colour = "grey84", linewidth = 0.36) +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high),
                orientation = "y", width = 0.14, linewidth = 0.58, lineend = "round") +
  geom_point(size = 2.10) +
  facet_wrap(~ outcome_short, ncol = 3, scales = "free_x") +
  scale_colour_manual(values = ASSOC_COLS, guide = "none") +
  scale_y_continuous(breaks = y_breaks_D, labels = y_labels_D,
                     limits = c(0.55, 6.35), expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4),
                     labels = label_number(accuracy = 0.1),
                     expand = expansion(mult = c(0.10, 0.12))) +
  labs(x = "Adjusted effect estimates (95% CI)", y = NULL) +
  theme_publication() +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text = element_text(size = TEXT_SMALL, lineheight = 0.92),
    axis.text.y = element_text(size = TEXT_SMALL, lineheight = 0.92),
    plot.margin = margin(6, 4, 4, 8)
  )

# ---------------------------------------------------------------------------
# Assemble and save main figure + standalone panels
# ---------------------------------------------------------------------------
save_plot_all_formats(pA, "Figure3_R1_final_panelA", MAIN_WIDTH_MM, A_HEIGHT_MM, PANEL_DIR)
save_plot_all_formats(pB, "Figure3_R1_final_panelB", BC_WIDTHS_MM[1], BC_HEIGHT_MM, PANEL_DIR)
save_plot_all_formats(pC, "Figure3_R1_final_panelC", BC_WIDTHS_MM[2], BC_HEIGHT_MM, PANEL_DIR)
save_plot_all_formats(pD, "Figure3_R1_final_panelD", MAIN_WIDTH_MM, D_HEIGHT_MM, PANEL_DIR)
BC_row <- wrap_elements(full = pB) + wrap_elements(full = pC) +
  plot_layout(widths = BC_WIDTHS_MM)
main_plot <- wrap_elements(full = pA) / wrap_elements(full = BC_row) /
  wrap_elements(full = pD) +
  plot_layout(heights = c(A_HEIGHT_MM, BC_HEIGHT_MM, D_HEIGHT_MM))
save_plot_all_formats(main_plot, "Figure3_R1_final", MAIN_WIDTH_MM, MAIN_HEIGHT_MM, FDIR)
cat("Saved main Fig.3 (4 formats) and standalone panels.\n")

# ---------------------------------------------------------------------------
# Fig.S3A: family composition heatmap
# ---------------------------------------------------------------------------
# Supplementary figures are out of scope for this final Fig.3 revision.
# The original Fig.S3 files remain untouched; set TRUE only to regenerate.
if (FALSE) {
family_comp <- rd(file.path(PDIR, "figS3_panelA.tsv"))
family_comp$transmission_group <- factor(as.character(family_comp$transmission_group),
                                         levels = DOCUMENTED_MODE_LEVELS)
family_comp$virus_family <- factor(as.character(family_comp$virus_family),
                                   levels = unique(as.character(family_comp$virus_family)))
pSA <- ggplot(family_comp, aes(x = transmission_group, y = virus_family, fill = group_fraction)) +
  geom_tile(colour = "white", linewidth = 0.32) +
  geom_text(data = family_comp |> filter(group_fraction >= 0.07),
            aes(label = label_percent(accuracy = 1)(group_fraction)),
            family = FIG_FONT, size = TEXT_SMALL / .pt, colour = "grey15") +
  scale_fill_gradient(low = "white", high = COL_BLUE_DARK,
                      labels = label_percent(accuracy = 1), name = "Within mode\nproportion") +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = TEXT_SMALL, lineheight = 0.92, face = "bold"),
    axis.text.y = element_text(size = TEXT_SMALL, face = "italic"),
    legend.position = "right",
    plot.margin = margin(4, 8, 4, 4)
  )

# ---------------------------------------------------------------------------
# Fig.S3B: within-mode lineage influence (two outcomes)
# ---------------------------------------------------------------------------
S3_OUTCOMES <- c("Host family breadth", "Maximum host taxonomic distance")
S3_LABELS <- c("Host family breadth Rate ratio", "Maximum host distance Difference")
lineage_plot <- rd(file.path(PDIR, "figS3_panelB.tsv")) |>
  filter(outcome %in% S3_OUTCOMES) |>
  mutate(outcome_short = factor(outcome, levels = S3_OUTCOMES, labels = S3_LABELS)) |>
  group_by(outcome_short) |>
  mutate(
    range_min = min(c(full_effect, leaveout_effect), na.rm = TRUE),
    range_max = max(c(full_effect, leaveout_effect), na.rm = TRUE),
    range_span = pmax(range_max - range_min, 0.25),
    endpoint = pmax(full_effect, leaveout_effect),
    label_x = endpoint + 0.12 * range_span,
    leader_x0 = endpoint + 0.03 * range_span,
    leader_x1 = endpoint + 0.09 * range_span
  ) |>
  ungroup()
null_SB <- lineage_plot |> distinct(outcome_short, null_value)
point_SB <- bind_rows(
  lineage_plot |> transmute(mode, outcome_short, state = "Full model", effect = full_effect),
  lineage_plot |> transmute(mode, outcome_short, state = "After lineage removal", effect = leaveout_effect)
)
pSB <- ggplot(lineage_plot, aes(y = mode, colour = mode)) +
  geom_vline(data = null_SB, aes(xintercept = null_value), inherit.aes = FALSE,
             linetype = "dashed", colour = "grey75", linewidth = 0.32) +
  geom_segment(aes(x = full_effect, xend = leaveout_effect, yend = mode),
               linewidth = 0.70, alpha = 0.80, lineend = "round") +
  geom_point(data = point_SB, aes(x = effect, y = mode, shape = state, colour = mode),
             size = 2.15, stroke = 0.55) +
  geom_segment(aes(x = leader_x0, xend = leader_x1, y = mode, yend = mode),
               inherit.aes = FALSE, colour = "grey55", linewidth = 0.28) +
  geom_text(aes(x = label_x, y = mode, label = removed_lineage), inherit.aes = FALSE,
            hjust = 0, family = FIG_FONT, fontface = "italic",
            size = TEXT_SMALL / .pt, colour = "grey20", lineheight = 0.90) +
  facet_wrap(~ outcome_short, ncol = 1, scales = "free_x") +
  scale_colour_manual(values = MODE_COLS, guide = "none") +
  scale_shape_manual(values = c("Full model" = 1, "After lineage removal" = 16), name = NULL) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 5),
                     labels = label_number(accuracy = 0.1),
                     expand = expansion(mult = c(0.08, 0.50))) +
  labs(x = "Adjusted transmission mode association", y = NULL) +
  theme_publication() +
  theme(
    panel.grid.major.y = element_blank(), legend.position = "bottom",
    strip.text = element_text(size = TEXT_SMALL, lineheight = 0.92),
    axis.text.y = element_text(size = TEXT_SMALL),
    plot.margin = margin(4, 24, 4, 4)
  )

save_plot_all_formats(pSA, "FigS3_R1_panelA", SUPP_WIDTH_MM, SA_HEIGHT_MM, PANEL_DIR)
save_plot_all_formats(pSB, "FigS3_R1_panelB", SUPP_WIDTH_MM, SB_HEIGHT_MM, PANEL_DIR)
supp_plot <- wrap_elements(full = pSA) / wrap_elements(full = pSB) +
  plot_layout(heights = c(SA_HEIGHT_MM, SB_HEIGHT_MM))
save_plot_all_formats(supp_plot, "FigS3_R1", SUPP_WIDTH_MM, SUPP_HEIGHT_MM, FDIR)
cat("Saved Fig.S3 (4 formats) and standalone panels.\n")
}  # end of out-of-scope Supplementary block
cat("plot_fig3_final.R finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n", sep = "")
