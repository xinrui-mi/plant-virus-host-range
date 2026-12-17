#!/usr/bin/env Rscript
# ============================================================================
# Supplementary Figure S1 (Plants R1): RdRp65 host taxonomic distance decay
#
# READ-ONLY: reads only the authoritative R1 formal result table copied to
# ../data/source/rdrp65_01_sharing_by_distance.tsv (SHA 5ec94771...). No
# statistic is recomputed; no value is hard-coded.
#
# Drawing design follows the ORIGINAL SUBMISSION code verbatim in structure:
#   public code package (stage 6 revision)/.../plot/figS1/
#     03_FigS1_publication_plot.R  (calls make_distance_decay_plot with
#       line_colour = COL_ORANGE, y_title = "Probability of sharing RdRp65
#       units (%)", show_pair_size = TRUE; saves 98 x 75 mm)
#     00_helpers.R  make_distance_decay_plot() / standardize_distance_table()
#     00_plot_theme.R  PUB_THEME(), COL_ORANGE, TEXT_SMALL/NORMAL
# Only differences: the input is the R1 formal table (old submitted table
# 04_RdRP65_host_sharing_by_distance.tsv is superseded), and exports include
# PNG/PDF/SVG/600-dpi TIFF in the Figure 1/2 preview convention.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(scales)
})

.args <- commandArgs(trailingOnly = FALSE)
SCRIPT <- normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)[1]]), winslash = "/")
ROOT   <- normalizePath(file.path(dirname(SCRIPT), ".."), winslash = "/")
SRC    <- file.path(ROOT, "data", "source")
PLOT   <- file.path(ROOT, "data", "plot")
FIG    <- file.path(ROOT, "figures")
for (d in c(PLOT, FIG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- Submission theme constants (figS1/00_plot_theme.R) -------------------
FONT      <- "Helvetica"
TEXT_SMALL  <- 6.8
TEXT_NORMAL <- 8.2
COL_ORANGE  <- "#E69F00"   # submission COL_ORANGE
COL_BLUE    <- "#3182BD"

PUB_THEME <- function(base_size = TEXT_NORMAL, base_family = FONT) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.title  = element_text(size = TEXT_NORMAL, face = "bold", colour = "black", family = base_family),
      axis.text   = element_text(size = TEXT_SMALL, face = "plain", colour = "black", family = base_family),
      axis.line   = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks  = element_line(linewidth = 0.42, colour = "black"),
      axis.ticks.length = grid::unit(1.4, "mm"),
      legend.title = element_text(size = TEXT_SMALL, face = "bold", colour = "black", family = base_family),
      legend.text  = element_text(size = TEXT_SMALL, face = "plain", colour = "black", family = base_family),
      legend.key   = element_blank(),
      strip.background = element_blank(),
      panel.grid   = element_blank(), panel.border = element_blank(),
      plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank()
    )
}

# Submission distance level map (figS1/00_helpers.R: distance_level_map)
distance_level_map <- c(
  "0" = "Same species", "1" = "Same genus", "2" = "Same family",
  "3" = "Same order", "4" = "Same class", "5" = "Same phylum",
  "6" = "Same kingdom"
)

# ---- Read formal input; use the same column resolution as the submission ---
s <- fread(file.path(SRC, "rdrp65_01_sharing_by_distance.tsv"), sep = "\t",
           header = TRUE, data.table = TRUE, showProgress = FALSE)
stopifnot(nrow(s) == 7L,
          identical(sort(s$taxonomy_distance), 0:6),
          all(s$sharing_probability >= 0 & s$sharing_probability <= 1),
          all(s$total_pairs > 0))

# standardize_distance_table(): use probability column directly if present,
# otherwise positive_pairs/total_pairs. Here sharing_probability exists, so the
# plotted probability is taken verbatim from the formal table (never recomputed).
x <- data.table(
  .distance = as.numeric(s$taxonomy_distance),
  .prob     = as.numeric(s$sharing_probability),
  .pair_n   = as.numeric(s$total_pairs)
)
setorder(x, .distance)
x[, .distance_label := factor(as.character(.distance),
                              levels = names(distance_level_map),
                              labels = unname(distance_level_map))]
fwrite(x, file.path(PLOT, "FigS1_plot_data.tsv"), sep = "\t")

# ---- make_distance_decay_plot() faithful reproduction --------------------
ymax <- max(x$.prob, na.rm = TRUE)
upper_break <- max(0.2, ceiling(ymax / 0.2) * 0.2)
y_breaks <- seq(0, upper_break, by = 0.2)

pair_vals <- x$.pair_n[is.finite(x$.pair_n) & x$.pair_n > 0]
pmin <- min(pair_vals); pmax <- max(pair_vals)
power_seq <- seq(floor(log10(pmin)), ceiling(log10(pmax)), by = 1)
pair_breaks <- 10^power_seq
pair_breaks <- pair_breaks[pair_breaks >= pmin * 0.8 & pair_breaks <= pmax * 1.25]
if (length(pair_breaks) < 2) {
  pair_breaks <- pretty(pair_vals, n = 3); pair_breaks <- pair_breaks[pair_breaks > 0]
}

pS1 <- ggplot(x, aes(x = .distance_label, y = .prob, group = 1)) +
  geom_line(linewidth = 0.72, colour = COL_ORANGE) +
  geom_point(aes(size = .pair_n), shape = 21, stroke = 0.58,
             fill = "white", colour = COL_ORANGE) +
  scale_size_continuous(
    trans = "log10", range = c(1.6, 4.2),
    name = "Host-pair count", breaks = pair_breaks,
    labels = scales::label_number(accuracy = 1, big.mark = ",")) +
  guides(size = guide_legend(
    title.position = "top", title.hjust = 0,
    override.aes = list(fill = "white", colour = COL_ORANGE, stroke = 0.55))) +
  scale_y_continuous(breaks = y_breaks, labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.05, 0.07))) +
  labs(x = "Host taxonomic distance",
       y = "Probability of sharing RdRp65 units (%)") +
  PUB_THEME() +
  theme(
    axis.text.x = element_text(angle = 23, hjust = 1, vjust = 1, face = "plain", family = FONT),
    legend.position = c(0.76, 0.67), legend.justification = c(0.5, 0.5),
    legend.background = element_rect(fill = scales::alpha("white", 0.88), colour = NA),
    legend.margin = margin(1.5, 1.5, 1.5, 1.5),
    legend.key.height = grid::unit(4.4, "mm"), legend.key.width = grid::unit(4.4, "mm")
  )

save_one <- function(plot, stem, w, h) {
  ggsave(file.path(FIG, paste0(stem, ".pdf")), plot, width = w, height = h, units = "mm",
         device = "pdf", bg = "white", limitsize = FALSE)
  svg_dev <- if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite else grDevices::svg
  ggsave(file.path(FIG, paste0(stem, ".svg")), plot, width = w, height = h, units = "mm",
         device = svg_dev, bg = "white", limitsize = FALSE)
  ggsave(file.path(FIG, paste0(stem, ".png")), plot, width = w, height = h, units = "mm",
         dpi = 600, device = "png", bg = "white", limitsize = FALSE)
  ggsave(file.path(FIG, paste0(stem, ".tiff")), plot, width = w, height = h, units = "mm",
         dpi = 600, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
}
# Submission save_triplet() size: 98 x 75 mm (FigS1_RdRp65_host_taxonomic_decay)
save_one(pS1, "FigS1_R1_preview", 98, 75)

cat("Supplementary Figure S1 (R1) written to", FIG, "\n")
cat("input SHA-mset: formal R1 table 5ec94771...; rows =", nrow(x),
    " pair_breaks =", paste(pair_breaks, collapse = ","), "\n")
