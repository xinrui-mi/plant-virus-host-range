#!/usr/bin/env Rscript
# ============================================================================
# Figure 2 (Plants R1 preview): Host taxonomic distance decay and viral
# phylogeny-host spectrum associations.
#
# READ-ONLY: reads only ../data/plot/*.tsv (built from authoritative snapshots
# by 01_build_plot_data.R). No analysis is rerun; no statistical value, count,
# order, or significance label is hard-coded.
#
# Design basis: the ORIGINAL SUBMISSION plotting code
#   public code package (stage 6 revision)/.../plot/fig2/03_Fig2_publication_plot.R (v14)
#   public code package (stage 6 revision)/.../plot/fig2/00_helpers.R / 00_plot_theme.R
# Panel A is restored to the single-Virus-TaxID point design (NO RdRp65 curve).
# Typography follows Figure 1 v4: Helvetica only, 6.8 pt body / 8.2 pt titles.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(scales)
})

.args <- commandArgs(trailingOnly = FALSE)
SCRIPT <- normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)[1]]), winslash = "/")
ROOT   <- normalizePath(dirname(SCRIPT), winslash = "/")  # figures/fig2 (data lives here)
PLOT   <- file.path(ROOT, "data", "plot")
FIG    <- ROOT  # write final images directly beside the script
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) fread(file.path(PLOT, f), sep = "\t", header = TRUE, data.table = TRUE, showProgress = FALSE)

# ---- Typography / palette (Figure 1 v4 + submission theme) ----------------
FONT      <- "Helvetica"
FS_BODY   <- 6.8
FS_TITLE  <- 8.2
COL_BLUE  <- "#3182BD"   # submission COL_BLUE
COL_ORANGE<- "#E69F00"   # submission COL_ORANGE
COL_GREY  <- "#D0D0D0"   # submission COL_GREY
COL_MID   <- "#6F6F6F"
COL_DARK  <- "#222222"
# C/D encoding separation (author request): two DISTINCT channels.
# Panel C = greyscale LIGHTNESS for phylogeny membership (all solid):
#   charcoal = in phylogeny, mid-grey = not in phylogeny (CI lines match).
# Panel D = BLUE FILL for significance: solid blue vs open blue outline.
COL_IN_PHYLO   <- "#3B3B3B"   # charcoal: in phylogeny (panel C)
COL_SOLID_GREY <- "#9A9A9A"   # mid grey: not in phylogeny (panel C)

PUB_THEME <- function() {
  theme_classic(base_size = FS_TITLE, base_family = FONT) +
    theme(
      plot.title = element_blank(), plot.subtitle = element_blank(),
      plot.caption = element_blank(),
      axis.title = element_text(size = FS_TITLE, face = "bold", colour = "black", family = FONT),
      axis.text  = element_text(size = FS_BODY, face = "plain", colour = "black", family = FONT),
      axis.line  = element_line(linewidth = 0.45, colour = "black"),
      axis.ticks = element_line(linewidth = 0.42, colour = "black"),
      axis.ticks.length = grid::unit(1.4, "mm"),
      legend.title = element_text(size = FS_BODY, face = "bold", colour = "black", family = FONT),
      legend.text  = element_text(size = FS_BODY, face = "plain", colour = "black", family = FONT),
      legend.key = element_blank(),
      strip.background = element_blank(),
      panel.grid = element_blank(), panel.border = element_blank(),
      plot.tag = element_text(size = FS_TITLE, face = "bold", family = FONT, colour = "black"),
      plot.margin = margin(4, 5, 4, 5)
    )
}
# annotate(size=) is in mm: 2.3895 mm == 6.8 pt (SVG rounds to 6.83)
ANNO_MM <- 6.8 / 72 * 25.4

# ---- Panel A: global distance decay (Virus TaxID only) ---------------------
A <- rd("panel_A_plot_data.tsv")
# Rebuild distance-level order (fwrite/fread drops factor level order).
A <- A[order(distance)]
A[, distance_label := factor(distance_label, levels = unique(distance_label))]
stopifnot(as.character(A$distance_label[1]) == "Same species",
          as.character(A$distance_label[7]) == "Same kingdom")
ymax <- max(A$probability)
upper_break <- max(0.2, ceiling(ymax/0.2)*0.2)
y_breaks <- seq(0, upper_break, by = 0.2)
pA <- ggplot(A, aes(x = distance_label, y = probability, group = 1)) +
  geom_line(linewidth = 0.72, colour = COL_BLUE) +
  geom_point(aes(size = total_pairs), shape = 21, stroke = 0.58,
             fill = "white", colour = COL_BLUE) +
  scale_size_continuous(
    trans = "log10", range = c(1.6, 4.2),
    name = "Number of host pairs",
    breaks = c(100, 1000, 10000, 100000, 1000000),
    labels = scales::label_number(accuracy = 1, big.mark = ",")) +
  scale_y_continuous(breaks = y_breaks, labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.05, 0.07))) +
  labs(x = "Host taxonomic distance", y = "Virus sharing probability (%)") +
  PUB_THEME() +
  theme(axis.text.x = element_text(angle = 23, hjust = 1, vjust = 1, face = "plain", family = FONT),
        legend.position = c(0.68, 0.62), legend.justification = c(0.5, 0.5),
        legend.background = element_rect(fill = scales::alpha("white", 0.88), colour = NA),
        legend.margin = margin(1.5, 1.5, 1.5, 1.5),
        legend.key.height = grid::unit(4.4, "mm"), legend.key.width = grid::unit(4.4, "mm"))

# ---- Panel B: degree-preserving null beta distribution --------------------
B <- rd("panel_B_plot_data.tsv")
st <- rd("panel_B_stats.tsv")
obs_beta <- as.numeric(st$value[st$metric == "observed_beta"])
emp_p    <- as.numeric(st$value[st$metric == "empirical_p"])
xr <- range(c(B$beta, obs_beta)); xs <- diff(xr)
# Submission-style count-scaled density curve, drawn as the dark arc over the
# grey histogram (identical to 03_Fig2_publication_plot.R / 00_helpers_Fig2.R:
# count_scaled_density_explicit(): density(x,from,to,n=512) * length(x) * binwidth,
# binwidth = diff(range(x))/bins, bins = 30; colour COL_MID, linewidth 0.72).
bx <- B$beta[is.finite(B$beta)]
br <- range(bx); bw <- diff(br) / 30
dk <- stats::density(bx, from = br[1], to = br[2], n = 512)
dens_dt <- data.table(x = dk$x, y_count_scaled = dk$y * length(bx) * bw)
pB <- ggplot(B, aes(x = beta)) +
  geom_histogram(bins = 30, fill = scales::alpha(COL_GREY, 0.70),
                 colour = "white", linewidth = 0.22) +
  geom_line(data = dens_dt, aes(x = x, y = y_count_scaled),
            inherit.aes = FALSE, colour = COL_MID, linewidth = 0.72) +
  geom_vline(xintercept = obs_beta, colour = COL_ORANGE, linewidth = 0.92) +
  annotate("text", x = obs_beta + 0.02*xs, y = Inf,
           label = as.expression(bquote("Observed " * beta * " = " * .(sprintf("%.3f", obs_beta)))),
           hjust = 0, vjust = 1.30, family = FONT, size = ANNO_MM, colour = COL_DARK) +
  scale_x_continuous(name = expression(bold("Logistic decay coefficient (" * beta * ")")),
                     expand = expansion(mult = c(0.04, 0.04))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.09))) +
  labs(y = "Number of permutations") +
  PUB_THEME()

# ---- Panel C: family-specific dyadic-robust beta forest -------------------
C <- rd("panel_C_plot_data.tsv")
# Rebuild the shared family row order (submission logic):
#   beta families sorted ascending by beta, phylo-only (Mitoviridae) first;
#   factor levels reversed so rows render top->bottom in that order.
Cbeta <- C[is.finite(beta)]
setorder(Cbeta, beta)
beta_families <- as.character(Cbeta$virus_family)
phylo_only    <- as.character(C[!is.finite(beta), virus_family])
family_order  <- c(phylo_only, beta_families)
C[, family_row := factor(virus_family, levels = rev(family_order))]
beta_xlim <- range(c(C$ci_low, C$ci_high, obs_beta), na.rm = TRUE)
pC <- ggplot(C, aes(y = family_row, x = beta)) +
  geom_hline(yintercept = seq_along(levels(C$family_row)), colour = "#EFEFEF", linewidth = 0.35) +
  geom_vline(xintercept = obs_beta, colour = COL_ORANGE, linewidth = 0.80, linetype = 2) +
  geom_segment(data = C[is.finite(ci_low) & is.finite(ci_high)],
               aes(x = ci_low, xend = ci_high, yend = family_row, colour = in_phylogeny),
               linewidth = 0.84, lineend = "round") +
  # Greyscale LIGHTNESS encodes phylogeny membership (all points solid):
  #   charcoal = in phylogeny, mid grey = not in phylogeny; CI lines match.
  geom_point(data = C[is.finite(beta) & in_phylogeny == TRUE],
             shape = 21, size = 2.35, stroke = 0.30, colour = COL_IN_PHYLO, fill = COL_IN_PHYLO) +
  geom_point(data = C[is.finite(beta) & in_phylogeny == FALSE],
             shape = 21, size = 2.35, stroke = 0.30, colour = COL_SOLID_GREY, fill = COL_SOLID_GREY) +
  scale_colour_manual(values = c(`TRUE` = COL_IN_PHYLO, `FALSE` = COL_SOLID_GREY), guide = "none") +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(name = expression(bold("Family-specific decay coefficient (" * beta * ")")),
                     limits = beta_xlim + c(-0.06, 0.03)) +
  labs(y = NULL) +
  PUB_THEME() +
  theme(axis.text.y = element_text(face = "italic", size = FS_BODY, family = FONT),
        axis.ticks.y = element_blank(), panel.grid.major.y = element_blank(),
        plot.margin = margin(2, 2, 2, 22))

# ---- Panel D: E1 main permutation rho dot plot -----------------------------
D <- rd("panel_D_plot_data.tsv")
# D uses the SAME family rows as C (submission layout: aligned rows).
D[, family_row := factor(virus_family, levels = rev(family_order))]
rho_xmax <- max(0.31, max(D$rho) + 0.03)
pD <- ggplot(D, aes(y = family_row, x = rho)) +
  geom_hline(yintercept = seq_along(levels(C$family_row)), colour = "#EFEFEF", linewidth = 0.35) +
  geom_vline(xintercept = 0, linewidth = 0.50, colour = "#9E9E9E", linetype = 2) +
  # Fill encodes significance within one blue family: solid blue = significant,
  # open (white fill, blue outline) = not significant.
  geom_point(data = D[significant == TRUE], shape = 21, size = 2.30, stroke = 0.46,
             colour = COL_BLUE, fill = COL_BLUE) +
  geom_point(data = D[significant == FALSE], shape = 21, size = 2.30, stroke = 0.46,
             colour = COL_BLUE, fill = "white") +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(name = expression(bold("Spearman correlation (" * rho * ")")),
                     limits = c(-0.01, rho_xmax), breaks = c(0, 0.10, 0.20, 0.30),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(y = NULL) +
  PUB_THEME() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

# ---- Shared C/D legend strip ----------------------------------------------
leg <- ggplot() +
  # Panel C key: greyscale lightness = phylogeny membership (both solid)
  annotate("point", x = 0.03, y = 0.72, shape = 21, size = 3.2, stroke = 0.35,
           colour = COL_IN_PHYLO, fill = COL_IN_PHYLO) +
  annotate("point", x = 0.30, y = 0.72, shape = 21, size = 3.2, stroke = 0.35,
           colour = COL_SOLID_GREY, fill = COL_SOLID_GREY) +
  # Panel D key: fill = significance (both blue outline)
  annotate("point", x = 0.55, y = 0.72, shape = 21, size = 3.2, stroke = 0.35,
           colour = COL_BLUE, fill = COL_BLUE) +
  annotate("point", x = 0.80, y = 0.72, shape = 21, size = 3.2, stroke = 0.35,
           colour = COL_BLUE, fill = "white") +
  annotate("text", x = 0.06, y = 0.35, label = "In phylogeny", hjust = 0,
           family = FONT, size = FS_BODY/ggplot2::.pt) +
  annotate("text", x = 0.33, y = 0.35, label = "Not in phylogeny", hjust = 0,
           family = FONT, size = FS_BODY/ggplot2::.pt) +
  annotate("text", x = 0.58, y = 0.35, label = "Significant", hjust = 0,
           family = FONT, size = FS_BODY/ggplot2::.pt) +
  annotate("text", x = 0.83, y = 0.35, label = "Not significant", hjust = 0,
           family = FONT, size = FS_BODY/ggplot2::.pt) +
  coord_cartesian(xlim = c(0,1), ylim = c(0,1)) + theme_void(base_family = FONT)

# ---- Bold Greek title variants for raster/SVG devices ---------------------
# R plotmath renders beta/rho with the base-14 Symbol font, which has NO bold
# face, so beta/rho look thinner than the surrounding bold title text. The
# base pdf device cannot render Unicode Greek (mbcsToSbcs failure -> "."), so
# PDF keeps the plotmath Symbol version. PNG/TIFF (ragg) and SVG (svglite) CAN
# render Unicode Greek in true Helvetica Bold; for those devices we override
# only the x-axis title with a bold Unicode string via xlab() (this does not
# change scale limits/breaks/expand). SVG stays selectable text (no showtext).
ax_title_bold <- function(fam = FONT) {
  theme(axis.title.x = element_text(size = FS_TITLE, face = "bold",
                                    family = fam, colour = "black"))
}
# NOTE: scale_x_continuous(name=) takes precedence over xlab(); we must
# re-specify the full scale (name + limits/breaks/expand) to override it.
pB_u <- pB +
  scale_x_continuous(name = "Logistic decay coefficient (\u03b2)",
                     expand = expansion(mult = c(0.04, 0.04))) + ax_title_bold()
pC_u <- pC +
  scale_x_continuous(name = "Family-specific decay coefficient (\u03b2)",
                     limits = beta_xlim + c(-0.06, 0.03)) + ax_title_bold()
pD_u <- pD +
  scale_x_continuous(name = "Spearman correlation (\u03c1)",
                     limits = c(-0.01, rho_xmax), breaks = c(0, 0.10, 0.20, 0.30),
                     expand = expansion(mult = c(0, 0.02))) + ax_title_bold()

# ---- Compose 2x2: A,B top; C,D bottom. Top row kept at ORIGINAL widths. --
# A:B = 1.08:0.92 (unchanged from the original submission-style layout);
# C:D = 1.20:0.80 (middle ground: C wider than the 1.08 version, D narrower).
compose_main <- function(pBx, pCx, pDx) {
  rt <- wrap_plots(list(wrap_elements(full = pA), wrap_elements(full = pBx)),
                   ncol = 2, widths = c(1.08, 0.92))
  cd <- wrap_plots(list(wrap_elements(full = pCx), wrap_elements(full = pDx)),
                   ncol = 2, widths = c(1.20, 0.80))
  rb <- wrap_plots(list(wrap_elements(full = cd),
                        wrap_elements(full = leg)),
                   ncol = 1, heights = c(0.93, 0.07))
  wrap_plots(list(wrap_elements(full = rt), wrap_elements(full = rb)),
             ncol = 1, heights = c(0.33, 0.67))
}
main     <- compose_main(pB,  pC,  pD)    # PDF: plotmath Symbol beta/rho
main_u   <- compose_main(pB_u, pC_u, pD_u) # PNG/SVG/TIFF: Unicode bold beta/rho
cd       <- wrap_plots(list(wrap_elements(full = pC),  wrap_elements(full = pD)),
                       ncol = 2, widths = c(1.20, 0.80))
cd_u     <- wrap_plots(list(wrap_elements(full = pC_u), wrap_elements(full = pD_u)),
                       ncol = 2, widths = c(1.20, 0.80))

save_one <- function(plot_pdf, plot_u, stem, w, h) {
  # PDF: base device cannot render Unicode Greek -> keep plotmath Symbol beta/rho
  ggsave(file.path(FIG, paste0(stem, ".pdf")), plot_pdf, width = w, height = h, units = "mm",
         device = "pdf", bg = "white", limitsize = FALSE)
  # SVG/PNG/TIFF: Unicode bold beta/rho in true Helvetica Bold
  svg_dev <- if (requireNamespace("svglite", quietly = TRUE)) svglite::svglite else grDevices::svg
  ggsave(file.path(FIG, paste0(stem, ".svg")), plot_u, width = w, height = h, units = "mm",
         device = svg_dev, bg = "white", limitsize = FALSE)
  ggsave(file.path(FIG, paste0(stem, ".png")), plot_u, width = w, height = h, units = "mm",
         dpi = 700, device = "png", bg = "white", limitsize = FALSE)
  ggsave(file.path(FIG, paste0(stem, ".tiff")), plot_u, width = w, height = h, units = "mm",
         dpi = 700, device = "tiff", compression = "lzw", bg = "white", limitsize = FALSE)
}
save_one(main, main_u, "Figure2_FINAL", 190, 210)




cat("Figure 2 FINAL written to", FIG, "\n")
cat("observed_beta =", obs_beta, " empirical_P =", emp_p,
    " null_n =", nrow(B), " C_families =", sum(is.finite(C$beta)),
    " D_sig =", sum(D$significant), "/", nrow(D), "\n")
